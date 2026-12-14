#!/bin/bash
#SBATCH --job-name=cfac
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=results/exp_factors/logs/%x_%A_%a.out
# Agent C factor analysis. Usage: sbatch [--array=...] src/exp_factors/factors.sbatch <mode> <session list file>
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
mode=$1; list=$2
s=$(sed -n ${SLURM_ARRAY_TASK_ID}p $list)
.venv/bin/python -I src/exp_factors/run_factors.py $s $mode results/exp_factors
