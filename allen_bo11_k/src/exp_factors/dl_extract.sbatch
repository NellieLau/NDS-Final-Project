#!/bin/bash
#SBATCH --job-name=cdl
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=results/exp_factors/logs/%x_%A_%a.out
# S1 (agent C): download one BO1.1 NWB (unless kept locally), extract windows + pupil/gaze, delete the NWB.
# Usage: sbatch --array=1-32%8 src/exp_factors/dl_extract.sbatch
set -euo pipefail
s=$(sed -n ${SLURM_ARRAY_TASK_ID}p results/exp_factors/all_sessions.txt)
BASE=https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache
if [ -s data/allen/session_$s.nwb ]; then
  nwb=data/allen/session_$s.nwb; tmp=0
else
  nwb=results/exp_factors/nwb_tmp/session_$s.nwb; tmp=1
  want=$(curl -sI $BASE/session_$s/session_$s.nwb | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
  wget -nv -c -O $nwb $BASE/session_$s/session_$s.nwb
  have=$(stat -c %s $nwb)
  [ "$have" = "$want" ] || { echo "size mismatch $have vs $want"; rm -f $nwb; exit 1; }
fi
trap '[ "$tmp" = 1 ] && rm -f $nwb' EXIT
.venv/bin/python -I src/exp_factors/extract_nwb.py $s $nwb results/exp_factors/win
