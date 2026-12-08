#!/bin/bash -l

#SBATCH --job-name mafft_hogs
#SBATCH --account evomics_projects
#SBATCH --output=mafft_hogs_%a.out

#SBATCH --ntasks 1

#SBATCH --cpus-per-task 1
#SBATCH --mem 8G
#SBATCH --time 48:00:00

#SBATCH --array=0-297%50
## set the range to the one printed by make_mafft_commands.py (298 batches expected for 29,137 HOGs)

## MAFFT environment
WP1_ROOT="${WP1_ROOT:-$HOME/evomics_projects/saschabrown/workpackage1}"
eval "$(conda shell.bash hook)"
conda activate "$WP1_ROOT/HOGprop_validation_project/software/mafft/env"

file="$WP1_ROOT/HOGprop_validation_project/analysis/03_branch_length_estimation/results/mafft_commands/batch_cmd.txt"
task_id=$(($SLURM_ARRAY_TASK_ID + 1))
command=$(sed -n "${task_id}p" $file)

## Execute commands
eval "$command"
