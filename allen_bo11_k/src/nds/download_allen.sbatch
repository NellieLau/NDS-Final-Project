#!/bin/bash
#SBATCH --job-name=nds_dl
#SBATCH --partition=cpu_short
#SBATCH --account=torch_pr_637_tandon_priority
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
# Download Allen Visual Coding Neuropixels tables + one session NWB from the public S3 bucket.
# Usage: sbatch src/nds/download_allen.sbatch [session_id ...]   (default 715093703)
set -euo pipefail
BASE=https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache
cd data/allen
wget -nv -c $BASE/units.csv $BASE/channels.csv $BASE/sessions.csv $BASE/probes.csv
for s in "${@:-715093703}"; do
  wget -nv -c $BASE/session_$s/session_$s.nwb
done
ls -l
