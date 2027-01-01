#!/bin/bash
# One job per section: sbatch --array=1-$(ls sections/*.h5ad | wc -l) lumen.slurm
#SBATCH --job-name=lumen
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
set -euo pipefail
file=$(ls sections/*.h5ad | sed -n "${SLURM_ARRAY_TASK_ID:-1}p")
apptainer run lumen.sif run "$file" "results/$(basename "$file" .h5ad)"
