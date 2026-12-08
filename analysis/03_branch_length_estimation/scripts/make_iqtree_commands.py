#!/usr/bin/env python3
"""Stage 03: write IQ-TREE branch-length commands for every HOG and every model, ranked by
size (largest first), and group them into batch lines for the Slurm array in job_iqtree.sh.

The command is the reference one (positional_orthology / Fastoma_v1, job_tree.txt):
    iqtree3 -s <HOG>.mft -m LG --tree-fix -t <HOG>.nwk --prefix <HOG>.iqtree.hogtopoLG --keep-ident
The only intended change is the model: it is run once for each of the 10 models in MODELS.
Other differences (file names, batching, Slurm memory) are listed in
IQTREE_models_for_branch_lengths_2026-12-08.pdf, section 5.

Inputs per HOG folder: the MAFFT alignment sequences.protId.fftns2.aln.faa and the HOG's own
.nwk tree (the single *.nwk file in the folder), used as they are.

Usage (on GenomeDK, with WP1_ROOT set or the default path; standard library only):
    python make_iqtree_commands.py            # 300 batches
    python make_iqtree_commands.py 500        # another number of batches

Writes to Stage 03 results/iqtree_commands/:
    hog_sizes.tsv     rank, HOG, number of proteins, alignment columns
    not_ready.tsv     HOGs without an alignment or without exactly one .nwk tree
    job_iqtree.txt    one IQ-TREE command per HOG x model, largest work first
    batch_cmd.txt     one line per Slurm task: large jobs alone, small jobs grouped
"""
import os
import sys
from pathlib import Path

ROOT = Path(os.environ.get("WP1_ROOT", Path.home() / "evomics_projects/saschabrown/workpackage1"))
REPO = ROOT / "HOGprop_validation_project"
HOGS = REPO / "analysis/02_fastoma_output_processing/results/pruned_export/hogs"
OUT = REPO / "analysis/03_branch_length_estimation/results/iqtree_commands"
N_BATCHES = int(sys.argv[1]) if len(sys.argv) > 1 else 300

IQTREE = "iqtree3"
ALN_NAME = "sequences.protId.fftns2.aln.faa"

# The 10 models: (tag used in the output prefix, IQ-TREE model, relative cost per site and tip).
# The tag follows the reference prefix "<HOG>.iqtree.hogtopoLG". Reasons: document, section 3.
MODELS = [
    ("LG",          "LG",           1),   # 1  the reference model, unchanged
    ("LG_G4",       "LG+G4",        4),   # 2  + Gamma rate variation
    ("LG_R4",       "LG+R4",        4),   # 3  + FreeRate rate variation
    ("LG_F_G4",     "LG+F+G4",      4),   # 4  + amino-acid frequencies of the alignment
    ("QPFAM_G4",    "Q.pfam+G4",    4),   # 5  newer Pfam matrix
    ("QPFAM_F_R4",  "Q.pfam+F+R4",  4),   # 6  newer matrix, richest single-matrix model
    ("JTT_G4",      "JTT+G4",       4),   # 7  JTT (FastTree / eggNOG 7 default matrix)
    ("WAG_G4",      "WAG+G4",       4),   # 8  WAG (Ensembl Compara, PANTHER)
    ("LG4X",        "LG4X",         4),   # 9  4-matrix mixture with FreeRate
    ("LG_C20_F_G4", "LG+C20+F+G4", 16),   # 10 20-profile mixture
]


def command(aln, tree, hog, tag, model):
    """The reference command with only -m (and the prefix that names the model) changed."""
    prefix = aln.parent / f"{hog}.iqtree.hogtopo{tag}"
    return f"{IQTREE} -s {aln} -m {model} --tree-fix -t {tree} --prefix {prefix} --keep-ident"


def alignment_size(path):
    """Number of sequences and alignment columns (length of the first sequence)."""
    n, length = 0, 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                n += 1
            elif n == 1:
                length += len(line.strip())
    return n, length


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    hogs, not_ready = [], []
    for hog_dir in sorted(HOGS.glob("*/HOG_*")):
        aln = hog_dir / ALN_NAME
        trees = sorted(hog_dir.glob("*.nwk"))
        if not aln.exists():
            not_ready.append((hog_dir.name, "no alignment"))
        elif len(trees) != 1:
            not_ready.append((hog_dir.name, f"{len(trees)} .nwk files (need exactly 1)"))
        else:
            n, length = alignment_size(aln)
            hogs.append((n, length, hog_dir.name, aln, trees[0]))

    # 1. Rank HOGs by size, largest first (proteins x columns; ties by name).
    hogs.sort(key=lambda h: (-h[0] * h[1], h[2]))
    with open(OUT / "hog_sizes.tsv", "w") as f:
        f.write("rank\thog\tn_proteins\taln_columns\n")
        for rank, (n, length, hog, _, _) in enumerate(hogs, 1):
            f.write(f"{rank}\t{hog}\t{n}\t{length}\n")
    with open(OUT / "not_ready.tsv", "w") as f:
        f.write("hog\treason\n")
        f.writelines(f"{h}\t{r}\n" for h, r in not_ready)

    # 2. One command per HOG x model. Work = proteins x columns x model cost.
    jobs = [(n * length * cost, command(aln, tree, hog, tag, model))
            for n, length, hog, aln, tree in hogs for tag, model, cost in MODELS]
    jobs.sort(key=lambda j: -j[0])
    (OUT / "job_iqtree.txt").write_text("\n".join(c for _, c in jobs) + "\n")

    # 3. Batches, as in make_mafft_commands.py: walk down the ranked list and fill each batch up to
    #    1/N_BATCHES of the total work, so the largest jobs run alone and small jobs are grouped.
    target = sum(w for w, _ in jobs) / N_BATCHES
    batches, current, work = [], [], 0
    for w, cmd in jobs:
        if current and work + w > target:
            batches.append(current)
            current, work = [], 0
        current.append(cmd)
        work += w
    if current:
        batches.append(current)
    (OUT / "batch_cmd.txt").write_text("\n".join(" ; ".join(b) for b in batches) + "\n")

    print(f"{len(hogs):,} HOGs ready, {len(not_ready):,} listed in not_ready.tsv")
    print(f"{len(jobs):,} IQ-TREE commands ({len(MODELS)} models per HOG)")
    print(f"{len(batches)} batches -> set  #SBATCH --array=0-{len(batches) - 1}  in job_iqtree.sh")
    print(f"files in {OUT}")


if __name__ == "__main__":
    main()
