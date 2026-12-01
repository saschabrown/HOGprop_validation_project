#!/bin/bash -l
#SBATCH --account=evomics_projects
#SBATCH --job-name=mafft_hogs
#SBATCH --array=0-299%50
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=mafft_hogs_%A_%a.out
#
# Stage 03: align one batch of pruned HOGs with MAFFT FFT-NS-2 (Slurm array task = batch).
# Script exception to the notebook-first rule, approved by Sascha on 2026-12-01.
#
# Before submitting (on GenomeDK, from this scripts/ folder):
#   1. conda activate ../../../software/mafft/env
#      python align_hogs_mafft.py plan --batches 300
#      -> prints RUN folder, the array range and the batch holding the largest HOG
#   2. Timing test with that batch only (B = batch printed by plan):
#      sbatch --array=B --export=ALL,RUN_DIR=<RUN folder> align_hogs_mafft.sh
#      check runtime/memory with: seff <jobid>; adjust --time / --mem below if needed
#   3. Full run:
#      sbatch --export=ALL,RUN_DIR=<RUN folder> align_hogs_mafft.sh
#   4. Afterwards: python align_hogs_mafft.py collect --run-dir <RUN folder>
# Resubmitting a batch is safe: finished alignments are checked and kept.
# The --array range must match the number of batches from `plan` (0 to batches-1).
set -euo pipefail

: "${RUN_DIR:?set RUN_DIR to the run folder printed by 'plan' (sbatch --export=ALL,RUN_DIR=...)}"
export WP1_ROOT="${WP1_ROOT:-$HOME/evomics_projects/saschabrown/workpackage1}"
REPO="$WP1_ROOT/HOGprop_validation_project"

eval "$(conda shell.bash hook)"
conda activate "$REPO/software/mafft/env"

echo "host $(hostname)  batch $SLURM_ARRAY_TASK_ID  cpus $SLURM_CPUS_PER_TASK  start $(date -Is)"
python "$REPO/analysis/03_branch_length_estimation/scripts/align_hogs_mafft.py" run \
    --run-dir "$RUN_DIR" --batch "$SLURM_ARRAY_TASK_ID" --threads "$SLURM_CPUS_PER_TASK"
echo "end $(date -Is)"
