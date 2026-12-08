#!/usr/bin/env python3
"""Stage 03: write one MAFFT command per HOG, ranked by size (largest first),
and group the commands into batch lines for the Slurm array in job_mafft.sh.

Usage (on GenomeDK, with WP1_ROOT set or the default path):
    python make_mafft_commands.py          # 300 batches
    python make_mafft_commands.py 500      # another number of batches

Writes to Stage 03 results/mafft_commands/:
    hog_sizes.tsv   rank, HOG, number of proteins (largest first)
    job_mafft.txt   one MAFFT command per HOG, in rank order
    batch_cmd.txt   one line per Slurm task: large HOGs alone, small HOGs grouped
"""
import os
import sys
from pathlib import Path

ROOT = Path(os.environ.get("WP1_ROOT", Path.home() / "evomics_projects/saschabrown/workpackage1"))
REPO = ROOT / "HOGprop_validation_project"
HOGS = REPO / "analysis/02_fastoma_output_processing/results/pruned_export/hogs"
OUT = REPO / "analysis/03_branch_length_estimation/results/mafft_commands"
N_BATCHES = int(sys.argv[1]) if len(sys.argv) > 1 else 300

# Same as the reference (positional_orthology job_alg.txt: plain `mafft in.fa > out.mft`, i.e.
# MAFFT's default FFT-NS-2), plus --anysymbol only: without it MAFFT stops with no output on
# sequences that contain U (selenocysteine) or O (pyrrolysine). For sequences without those
# letters the alignment is unchanged (checked on HOG_00000001: byte-identical).
MAFFT = "mafft --anysymbol"

# 1. Count the proteins in every HOG's protein FASTA.
hogs = []
for fasta in HOGS.glob("*/HOG_*/sequences.protId.faa"):
    with open(fasta) as f:
        n = sum(line.startswith(">") for line in f)
    hogs.append((n, fasta))

# 2. Rank by size, largest first (ties by HOG name).
hogs.sort(key=lambda h: (-h[0], h[1].parent.name))

OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "hog_sizes.tsv", "w") as f:
    f.write("rank\thog\tn_proteins\n")
    for rank, (n, fasta) in enumerate(hogs, 1):
        f.write(f"{rank}\t{fasta.parent.name}\t{n}\n")


# 3. One command per HOG, as in the reference: the alignment goes next to the input as .mft.
def command(fasta):
    return f"{MAFFT} {fasta} > {fasta.with_suffix('.mft')}"


commands = [command(fasta) for _, fasta in hogs]
(OUT / "job_mafft.txt").write_text("\n".join(commands) + "\n")

# 4. Batches by size. Work for one HOG is estimated as (number of proteins)^2, because MAFFT's
#    time grows roughly with the square of the HOG size. Walking down the ranked list, commands
#    are added to the current batch until it holds about 1/N_BATCHES of the total work; then a new
#    batch starts. So the largest HOGs each get a batch of their own, and the many small HOGs are
#    grouped into batches of hundreds.
target = sum(n * n for n, _ in hogs) / N_BATCHES
batches, current, work = [], [], 0
for (n, _), cmd in zip(hogs, commands):
    if current and work + n * n > target:
        batches.append(current)
        current, work = [], 0
    current.append(cmd)
    work += n * n
if current:
    batches.append(current)
(OUT / "batch_cmd.txt").write_text("\n".join(" ; ".join(b) for b in batches) + "\n")
sizes = [len(b) for b in batches]
print(f"batch sizes: first batch {sizes[0]} HOG(s), last batch {sizes[-1]} HOGs, "
      f"{sum(1 for x in sizes if x == 1)} batches with a single HOG")

print(f"{len(hogs):,} HOGs, largest {hogs[0][1].parent.name} ({hogs[0][0]:,} proteins)")
print(f"{len(batches)} batches -> set  #SBATCH --array=0-{len(batches) - 1}  in job_mafft.sh")
print(f"files in {OUT}")
