#!/usr/bin/env python3
"""Stage 03: collect the IQ-TREE runs written by job_iqtree.sh.

For every HOG in results/iqtree_commands/hog_sizes.tsv and every model in
make_iqtree_commands.MODELS, reads <HOG folder>/<HOG>.iqtree.hogtopo<model>.iqtree and records log-likelihood,
number of free parameters, BIC and total tree length. Picks the best model per HOG by BIC.

Usage (on GenomeDK):  python collect_iqtree_results.py
Writes to Stage 03 results/iqtree_commands/:
    model_fits.tsv      one row per HOG x model (status, logL, k, BIC, tree length)
    best_model.tsv      one row per HOG: best model by BIC and the path of its .treefile
    model_summary.tsv   how often each model is best
    failed.tsv          runs with a .log but no .treefile, with the last ERROR line of the log
"""
import re
from collections import Counter
from make_iqtree_commands import HOGS, OUT, MODELS

PATTERNS = {
    "logL": r"Log-likelihood of the tree:\s*(-?[\d.]+)",
    "k": r"Number of free parameters \(#branches \+ #model parameters\):\s*(\d+)",
    "BIC": r"Bayesian information criterion \(BIC\) score:\s*(-?[\d.]+)",
    "tree_length": r"Total tree length \(sum of branch lengths\):\s*([\d.]+)",
}

hog_dirs = {d.name: d for d in HOGS.glob("*/HOG_*")}
hogs = [line.split("\t")[1] for line in (OUT / "hog_sizes.tsv").read_text().splitlines()[1:]]

fits, best, failed, wins, status_count = [], [], [], Counter(), Counter()
for hog in hogs:
    run = hog_dirs[hog]
    rows = []
    for tag, model, _ in MODELS:
        report = run / f"{hog}.iqtree.hogtopo{tag}.iqtree"
        values = {}
        if not (run / f"{hog}.iqtree.hogtopo{tag}.treefile").exists():
            status = "failed" if (run / f"{hog}.iqtree.hogtopo{tag}.log").exists() else "missing"
        else:
            text = report.read_text()
            values = {k: (m.group(1) if (m := re.search(p, text)) else "") for k, p in PATTERNS.items()}
            status = "ok"
        status_count[status] += 1
        if status == "failed":
            errors = [l for l in (run / f"{hog}.iqtree.hogtopo{tag}.log").read_text().splitlines()
                      if l.startswith("ERROR")]
            failed.append([hog, model, errors[-1] if errors else ""])
        fits.append([hog, model, status] + [values.get(k, "") for k in PATTERNS])
        if values.get("BIC"):
            rows.append((float(values["BIC"]), tag, model))
    if rows:
        bic, tag, model = min(rows)
        wins[model] += 1
        best.append([hog, model, f"{bic:.4f}", str(len(rows)), str(run / f"{hog}.iqtree.hogtopo{tag}.treefile")])

OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "model_fits.tsv", "w") as f:
    f.write("hog\tmodel\tstatus\t" + "\t".join(PATTERNS) + "\n")
    f.writelines("\t".join(r) + "\n" for r in fits)
with open(OUT / "best_model.tsv", "w") as f:
    f.write("hog\tbest_model\tBIC\tmodels_finished\ttreefile\n")
    f.writelines("\t".join(r) + "\n" for r in best)
with open(OUT / "model_summary.tsv", "w") as f:
    f.write("model\tbest_in_n_hogs\n")
    f.writelines(f"{model}\t{wins[model]}\n" for _, model, _ in MODELS)
with open(OUT / "failed.tsv", "w") as f:
    f.write("hog\tmodel\tlast_error\n")
    f.writelines("\t".join(r) + "\n" for r in failed)
print(f"{len(hogs):,} HOGs; runs: " + ", ".join(f"{k} {v:,}" for k, v in status_count.items()))
print("best model by BIC: " + ", ".join(f"{m} {n:,}" for m, n in wins.most_common()))
print(f"files in {OUT}")
