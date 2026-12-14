#!/bin/bash
#SBATCH --job-name=merged
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --array=1-32
#SBATCH --output=logs/%x_%A_%a.out
# Merged plan SQ1-SQ3, one BO1.1 session per task. Run from repo root. NOT submitted until the plan is approved.
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
s=$(tail -n +2 src/saturation/bo11_counts.csv | cut -d, -f1 | sed -n ${SLURM_ARRAY_TASK_ID}p)
mkdir -p results/exp_merged/per_session
.venv/bin/python -I src/exp_merged/merged.py $s results/exp_merged/per_session/merged_$s.json
