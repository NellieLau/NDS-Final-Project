#!/bin/bash
#SBATCH --job-name=nds_e0
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=logs/%x_%j.out
# E0: load session 715093703 -> npz, check unit counts, reproduce smoke-test numbers.
set -euo pipefail
PY=.venv/bin/python; D=data/allen; O=results/e0_repro; S=src/smoke_test
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
$PY -I $S/load_allen.py $D/session_715093703.nwb $D/units.csv $D/channels.csv $D/allen_dg.npz | tee $O/load_log.txt
$PY -I $S/analysis_allen.py $D/allen_dg.npz $O/res_allen.json | tee $O/analysis_log.txt
$PY -I src/nds/e0_curves_running.py $S/analysis_allen.py $D/allen_dg.npz $O/res_allen_running.json | tee $O/running_log.txt
echo '== compare res_allen';         $PY -I src/nds/e0_compare.py results/smoke_test/res_allen.json $O/res_allen.json
echo '== compare res_allen_running'; $PY -I src/nds/e0_compare.py results/smoke_test/res_allen_running.json $O/res_allen_running.json
echo E0_DONE
