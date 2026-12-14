#!/bin/bash
#SBATCH --job-name=exporig
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --array=1-32
#SBATCH --output=logs/%x_%A_%a.out
# Agent B: K's original proposal on one BO1.1 session per task. Run from repo root. (NOT submitted yet: waiting for plan review)
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
s=$(tail -n +2 src/saturation/bo11_counts.csv | cut -d, -f1 | sed -n ${SLURM_ARRAY_TASK_ID}p)
mkdir -p results/exp_original/sessions
.venv/bin/python -I src/exp_original/run_session.py results/saturation/dg_$s.npz results/exp_original/sessions/orig_$s.json
