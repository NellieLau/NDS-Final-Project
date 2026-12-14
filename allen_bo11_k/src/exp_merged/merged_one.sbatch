#!/bin/bash
#SBATCH --job-name=merged1
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
mkdir -p results/exp_merged/per_session
SECONDS=0; .venv/bin/python -I src/exp_merged/merged.py $1 results/exp_merged/per_session/merged_$1.json; echo "elapsed ${SECONDS}s"
