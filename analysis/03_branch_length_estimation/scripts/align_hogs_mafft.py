#!/usr/bin/env python3
"""Align every pruned HOG with MAFFT (FFT-NS-2), batched for a Slurm array.

Stage 03 · branch-length estimation. Script exception to the notebook-first rule,
approved by Sascha on 2026-12-01. The explained single-HOG version of the same method
is notebooks/MAFFT_align_HOGs.ipynb.

Steps (run from any directory; paths come from WP1_ROOT):

  python align_hogs_mafft.py plan [--batches 300]
      Scan hogs/<bin>/HOG_*/, pick the protein FASTA (name contains "prot", e.g.
      sequences.protId.faa), count proteins, split all HOGs into balanced batches and
      create a run folder. Prints the run folder and the batch holding the largest HOG.

  python align_hogs_mafft.py run --run-dir RUN --batch I [--threads N]
      Align all HOGs of batch I (Slurm: I = $SLURM_ARRAY_TASK_ID). Each alignment is
      written next to its input, in the HOG folder:  <input stem>.fftns2.aln.faa
      (e.g. sequences.protId.fftns2.aln.faa). Existing alignments are checked and kept,
      never overwritten. One ledger row per HOG goes to RUN/ledgers/batch_I.tsv.

  python align_hogs_mafft.py collect --run-dir RUN
      Merge all batch ledgers and list HOGs that failed or have no ledger row.

Checks per HOG: protein FASTA names unique and equal (in order) to members.tsv protId;
no empty sequences; alignment has the same names in the same order, equal row lengths,
and each row without gaps equals its input sequence (case-insensitive).
"""
import argparse
import csv
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from collections import Counter
from datetime import datetime
from pathlib import Path
from tempfile import mkdtemp

MODE_NAME = "FFT-NS-2"
MODE_TAG = "fftns2"
MAFFT_ARGS = ["--amino", "--anysymbol", "--retree", "2", "--maxiterate", "0"]
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
PROT_PATTERN = re.compile(r"prot", re.IGNORECASE)
LEDGER_FIELDS = ["hog", "folder", "input_fasta", "n_seqs", "min_len", "max_len",
                 "nonstandard_residues", "columns", "status", "seconds", "threads",
                 "sha256_input", "sha256_alignment", "alignment", "detail"]
OK_STATUSES = {"aligned", "verified_existing"}


# ---------------------------------------------------------------- paths
def project_paths():
    root = Path(os.environ.get("WP1_ROOT", Path.home() / "evomics_projects/saschabrown/workpackage1"))
    analysis = root / "HOGprop_validation_project" / "analysis"
    return {
        "root": root,
        "hog_root": analysis / "02_fastoma_output_processing" / "results" / "pruned_export" / "hogs",
        "results": analysis / "03_branch_length_estimation" / "results",
    }


def protein_fasta(folder):
    """The input FASTA: a *.faa whose name contains 'prot' and is not an alignment."""
    hits = [p for p in folder.glob("*.faa")
            if PROT_PATTERN.search(p.name) and ".aln." not in p.name and not p.name.startswith(".")]
    if len(hits) != 1:
        raise ValueError(f"expected 1 protein FASTA, found {len(hits)}: {[p.name for p in hits]}")
    return hits[0]


def alignment_path(fasta):
    return fasta.with_name(f"{fasta.stem}.{MODE_TAG}.aln.faa")


# ---------------------------------------------------------------- FASTA and checks
def read_fasta(path):
    records, name, chunks = [], None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name, chunks = line[1:].split()[0], []
            elif name is None:
                raise ValueError(f"sequence before first header in {path.name}")
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def load_hog(folder, fasta):
    with open(folder / "members.tsv", newline="") as stream:
        members = [row["protId"] for row in csv.DictReader(stream, delimiter="\t")]
    records = read_fasta(fasta)
    names = [n for n, _ in records]
    if len(set(names)) != len(names):
        raise ValueError("duplicate sequence names")
    if names != members:
        raise ValueError(f"FASTA names differ from members.tsv protId order ({len(names)} vs {len(members)})")
    if any(not s for _, s in records):
        raise ValueError("empty sequence")
    lengths = [len(s) for _, s in records]
    return records, {
        "n_seqs": len(records), "min_len": min(lengths), "max_len": max(lengths),
        "nonstandard_residues": sum(1 for _, s in records for c in s.upper() if c not in STANDARD_AA),
        "sha256_input": hashlib.sha256(fasta.read_bytes()).hexdigest(),
    }


def check_alignment(records, aln):
    aligned = read_fasta(aln)
    if [n for n, _ in aligned] != [n for n, _ in records]:
        raise ValueError("aligned names or order differ from input")
    widths = {len(s) for _, s in aligned}
    if len(widths) != 1:
        raise ValueError(f"rows have different lengths: {sorted(widths)[:5]}")
    for (name, seq), (_, row) in zip(records, aligned):
        if row.replace("-", "").upper() != seq.upper():
            raise ValueError(f"degapped row differs from input for {name}")
    return widths.pop()


# ---------------------------------------------------------------- MAFFT
def mafft_info():
    path = shutil.which("mafft")
    if path is None:
        sys.exit("mafft not on PATH: activate software/mafft/env first")
    version = subprocess.run([path, "--version"], capture_output=True, text=True).stderr.strip()
    return path, version


def run_mafft(mafft, fasta, aln, log_path, threads):
    """Write the alignment to a hidden temp file, then link it to its final name.
    os.link fails if the final file exists, so nothing is ever overwritten."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = aln.with_name(f".{aln.name}.{os.getpid()}.tmp")
    cmd = [mafft, *MAFFT_ARGS, "--thread", str(threads), str(fasta)]
    start = time.time()
    try:
        with open(tmp, "w") as out, open(log_path, "w") as log:
            log.write("command: " + " ".join(cmd) + "\n")
            log.flush()
            code = subprocess.run(cmd, stdout=out, stderr=log).returncode
        if code != 0:
            raise RuntimeError(f"mafft exit code {code}, see {log_path}")
        os.link(tmp, aln)
    finally:
        tmp.unlink(missing_ok=True)
    return time.time() - start


def align_hog(folder, hog_root, run_dir, mafft, threads):
    row = {"hog": folder.name, "folder": str(folder.relative_to(hog_root)), "threads": threads}
    try:
        fasta = protein_fasta(folder)
        row["input_fasta"] = fasta.name
        records, info = load_hog(folder, fasta)
    except (OSError, ValueError, KeyError) as exc:
        return {**row, "status": "input_error", "detail": str(exc)}
    row.update(info)
    aln = alignment_path(fasta)
    row["alignment"] = aln.name
    if info["n_seqs"] < 2:
        return {**row, "status": "too_few_sequences"}
    status = "verified_existing" if aln.exists() else "aligned"
    if status == "aligned":
        log = run_dir / "logs" / folder.parent.name / f"{folder.name}.mafft.log"
        try:
            row["seconds"] = round(run_mafft(mafft, fasta, aln, log, threads), 2)
        except FileExistsError:
            status = "verified_existing"          # another job finished it first
        except (OSError, RuntimeError) as exc:
            return {**row, "status": "mafft_error", "detail": str(exc)}
    try:
        row["columns"] = check_alignment(records, aln)
    except ValueError as exc:
        bad = "existing_invalid" if status == "verified_existing" else "alignment_error"
        return {**row, "status": bad, "detail": str(exc)}
    row["sha256_alignment"] = hashlib.sha256(aln.read_bytes()).hexdigest()
    return {**row, "status": status}


# ---------------------------------------------------------------- steps
def count_sequences(fasta):
    with open(fasta) as handle:
        return sum(1 for line in handle if line.startswith(">"))


def pack_batches(hogs, n_batches):
    """Largest HOG first, each into the batch with the least estimated work (n_seqs squared)."""
    loads = [0] * n_batches
    assignment = {}
    for hog, n in sorted(hogs, key=lambda x: (-x[1], x[0])):
        b = min(range(n_batches), key=lambda i: (loads[i], i))
        assignment[hog] = b
        loads[b] += n * n
    return assignment, loads


def cmd_plan(args):
    paths = project_paths()
    hog_root = paths["hog_root"]
    if not hog_root.is_dir():
        sys.exit(f"HOG folder not found: {hog_root}")
    mafft, version = mafft_info()
    folders = sorted(p for p in hog_root.glob("*-*/HOG_*") if p.is_dir())
    print(f"{len(folders):,} HOG folders under {hog_root}", flush=True)
    rows = []
    for i, folder in enumerate(folders, 1):
        row = {"hog": folder.name, "folder": str(folder.relative_to(hog_root))}
        try:
            fasta = protein_fasta(folder)
            row.update(input_fasta=fasta.name, n_seqs=count_sequences(fasta))
        except ValueError as exc:
            row.update(batch="", detail=str(exc))
        rows.append(row)
        if i % 5000 == 0:
            print(f"  scanned {i:,}", flush=True)
    usable = [(r["hog"], r["n_seqs"]) for r in rows if "n_seqs" in r]
    n_batches = max(1, min(args.batches, len(usable)))
    assignment, loads = pack_batches(usable, n_batches)
    for r in rows:
        if r["hog"] in assignment:
            r["batch"] = assignment[r["hog"]]

    paths["results"].mkdir(parents=True, exist_ok=True)
    run_dir = Path(mkdtemp(prefix=f"mafft_{MODE_TAG}_{datetime.now():%Y-%m-%d}_", dir=paths["results"]))
    with open(run_dir / "batches.tsv", "w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=["hog", "folder", "input_fasta", "n_seqs", "batch", "detail"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    provenance = {
        "created": datetime.now().astimezone().isoformat(timespec="seconds"),
        "host": platform.node(), "python": sys.version.split()[0],
        "script": str(Path(__file__).resolve()),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "mafft_path": mafft, "mafft_version": version,
        "mafft_mode": MODE_NAME, "mafft_args": MAFFT_ARGS,
        "hog_root": str(hog_root), "n_hogs": len(rows), "n_batches": n_batches,
        "alignment_name": f"<input stem>.{MODE_TAG}.aln.faa in each HOG folder",
    }
    (run_dir / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    largest = max(usable, key=lambda x: x[1]) if usable else None
    print(f"run folder: {run_dir}")
    print(f"HOGs to align: {len(usable):,} in {n_batches} batches (array=0-{n_batches - 1})")
    print(f"not usable (no single protein FASTA): {len(rows) - len(usable):,}")
    if largest:
        print(f"largest HOG {largest[0]} ({largest[1]:,} proteins) is in batch {assignment[largest[0]]}")
    print(f"MAFFT {version} {' '.join(MAFFT_ARGS)}")


def load_run(run_dir):
    run_dir = Path(run_dir)
    prov_path = run_dir / "provenance.json"
    if not prov_path.is_file():
        sys.exit(f"no provenance.json in {run_dir}; run `plan` first")
    return run_dir, json.loads(prov_path.read_text())


def cmd_run(args):
    run_dir, prov = load_run(args.run_dir)
    mafft, version = mafft_info()
    if version != prov["mafft_version"] or prov["mafft_args"] != MAFFT_ARGS:
        sys.exit(f"MAFFT {version} / options differ from the plan ({prov['mafft_version']}); use the same env")
    batch = args.batch if args.batch is not None else os.environ.get("SLURM_ARRAY_TASK_ID")
    if batch is None:
        sys.exit("give --batch or run inside a Slurm array")
    threads = args.threads or int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    hog_root = Path(prov["hog_root"])
    with open(run_dir / "batches.tsv", newline="") as stream:
        folders = [hog_root / r["folder"] for r in csv.DictReader(stream, delimiter="\t")
                   if r["batch"] == str(batch)]
    if not folders:
        sys.exit(f"no HOGs in batch {batch}")
    ledger = run_dir / "ledgers" / f"batch_{batch}.tsv"
    ledger.parent.mkdir(exist_ok=True)
    counts = Counter()
    print(f"batch {batch}: {len(folders)} HOGs, {threads} threads, MAFFT {version}", flush=True)
    with open(ledger, "w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=LEDGER_FIELDS, delimiter="\t")
        w.writeheader()
        for i, folder in enumerate(folders, 1):
            row = align_hog(folder, hog_root, run_dir, mafft, threads)
            w.writerow(row)
            stream.flush()
            counts[row["status"]] += 1
            print(f"{i}/{len(folders)} {row['hog']} n={row.get('n_seqs')} {row['status']} "
                  f"{row.get('seconds', '')} {row.get('detail', '')}", flush=True)
    print(dict(counts))
    if set(counts) - OK_STATUSES:
        sys.exit(1)        # non-zero exit so failed batches are visible in sacct


def cmd_collect(args):
    run_dir, _ = load_run(args.run_dir)
    with open(run_dir / "batches.tsv", newline="") as stream:
        plan = list(csv.DictReader(stream, delimiter="\t"))
    results = {}
    for ledger in sorted((run_dir / "ledgers").glob("batch_*.tsv")):
        with open(ledger, newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                results[row["hog"]] = row
    attention = []
    for p in plan:
        row = results.get(p["hog"])
        if p["batch"] == "":
            attention.append({"hog": p["hog"], "reason": p["detail"]})
        elif row is None:
            attention.append({"hog": p["hog"], "reason": f"no ledger row (batch {p['batch']})"})
        elif row["status"] not in OK_STATUSES:
            attention.append({"hog": p["hog"], "reason": f"{row['status']}: {row['detail']}"})
    with open(run_dir / "all_alignments.tsv", "w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=LEDGER_FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(results[h] for h in sorted(results))
    with open(run_dir / "needs_attention.tsv", "w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=["hog", "reason"], delimiter="\t")
        w.writeheader()
        w.writerows(attention)
    print(f"planned {len(plan):,}; ledger rows {len(results):,}; needs attention {len(attention):,}")
    print(dict(Counter(r["status"] for r in results.values())))
    print(f"see {run_dir / 'needs_attention.tsv'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="step", required=True)
    p = sub.add_parser("plan")
    p.add_argument("--batches", type=int, default=300)
    p.set_defaults(func=cmd_plan)
    r = sub.add_parser("run")
    r.add_argument("--run-dir", required=True)
    r.add_argument("--batch", type=int)
    r.add_argument("--threads", type=int)
    r.set_defaults(func=cmd_run)
    c = sub.add_parser("collect")
    c.add_argument("--run-dir", required=True)
    c.set_defaults(func=cmd_collect)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
