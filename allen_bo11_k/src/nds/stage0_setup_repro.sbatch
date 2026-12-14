#!/bin/bash
#SBATCH --job-name=nds_s0
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x_%j.out
# Stage 0: finish the venv, rebuild allen_dg.npz from the NWB, rerun the smoke-test analysis (seed 0).
set -euo pipefail
export TMPDIR=/scratch/qt2113/pip_tmp PIP_CACHE_DIR=/scratch/qt2113/pip_cache
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
.venv/bin/pip install -q numpy scipy pandas h5py scikit-learn matplotlib
.venv/bin/python -I -c "import numpy,scipy,pandas,h5py,sklearn,matplotlib;print('env ok', numpy.__version__, sklearn.__version__)"
D=data/allen; R=results/stage0_repro
.venv/bin/python -I src/smoke_test/load_allen.py $D/session_715093703.nwb $D/units.csv $D/channels.csv $D/allen_dg_715093703.npz | tee $R/load_log.txt
date; .venv/bin/python -I src/smoke_test/analysis_allen.py $D/allen_dg_715093703.npz $R/res_allen.json > $R/analysis_log.txt 2>&1; date
echo STAGE0_DONE
