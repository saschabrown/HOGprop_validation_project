#!/bin/bash -l

#SBATCH --job-name iqtree_hogs
#SBATCH --account evomics_projects
#SBATCH --output=iqtree_hogs_%a.out

#SBATCH --ntasks 1

#SBATCH --cpus-per-task 1
#SBATCH --mem 32G
#SBATCH --time 48:00:00

#SBATCH --array=0-299%50
## set the range to the one printed by make_iqtree_commands.py

## IQ-TREE environment (IQ-TREE 3.1.4, the version used by the reference run)
WP1_ROOT="${WP1_ROOT:-$HOME/evomics_projects/saschabrown/workpackage1}"
eval "$(conda shell.bash hook)"
conda activate "$WP1_ROOT/HOGprop_validation_project/software/iqtree/env"

file="$WP1_ROOT/HOGprop_validation_project/analysis/03_branch_length_estimation/results/iqtree_commands/batch_cmd.txt"
task_id=$(($SLURM_ARRAY_TASK_ID + 1))
command=$(sed -n "${task_id}p" $file)

## Execute commands
eval "$command"
