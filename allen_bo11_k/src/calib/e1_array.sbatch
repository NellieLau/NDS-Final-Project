#!/bin/bash
#SBATCH --job-name=calib_e1
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --array=1-30
#SBATCH --output=logs/%x_%A_%a.out
# E1 + E1b calibration, one V1 session per task (results/exp_factors/v1_sessions.txt). Run from repo root.
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
s=$(sed -n ${SLURM_ARRAY_TASK_ID}p results/exp_factors/v1_sessions.txt)
mkdir -p results/calib/e1
.venv/bin/python -I src/calib/e1_sim.py $s results/calib/e1/e1_$s.json 20
