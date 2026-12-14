#!/bin/bash
#SBATCH --job-name=d2weak
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --array=1-32
#SBATCH --output=logs/%x_%A_%a.out
# D2 calibration: one BO1.1 session per array task. Run from repo root.
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
s=$(tail -n +2 src/saturation/bo11_counts.csv | cut -d, -f1 | sed -n ${SLURM_ARRAY_TASK_ID}p)
mkdir -p results/d2/weak
.venv/bin/python -I src/saturation/d2_sim.py $s results/d2/weak/d2_$s.npz 20 weak
