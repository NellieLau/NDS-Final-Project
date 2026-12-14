#!/bin/bash
#SBATCH --job-name=sat
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=05:00:00
#SBATCH --output=logs/%x_%j.out
# One BO1.1 session: download NWB if missing -> load_allen.py -> saturation.py.
# Usage (from repo root): sbatch src/saturation/run_session.sbatch <session_id> [keep]
#   keep = do not delete the NWB afterwards (default: delete, except 715093703)
set -euo pipefail
s=$1; keep=${2:-}
ROOT=$PWD; PY="$ROOT/.venv/bin/python -I"; D=$ROOT/data/allen; OUT=$ROOT/results/saturation
BASE=https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
mkdir -p $OUT
nwb=$D/session_$s.nwb
if [ ! -s $nwb ]; then
  wget -nv -c -O $nwb $BASE/session_$s/session_$s.nwb
fi
$PY src/saturation/load_allen.py $nwb $D/units.csv $D/channels.csv $OUT/dg_$s.npz > $OUT/load_$s.log 2>&1
$PY src/saturation/saturation.py $OUT/dg_$s.npz $OUT/sat_$s.json > $OUT/sat_$s.log 2>&1
if [ -z "$keep" ] && [ "$s" != 715093703 ]; then rm -f $nwb; fi
echo "done $s"
