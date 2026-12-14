#!/bin/bash
# download (resumable, size-checked) one BO1.1 NWB and extract dg_<sid>.npz with K's load_allen.py
s=$1
BASE=https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache
PY=${PY:-python3}
cd "$(dirname "$0")"
nwb=data/allen/session_$s.nwb
[ -s results/saturation/dg_$s.npz ] && { echo "$s npz exists"; exit 0; }
want=$(curl -sI $BASE/session_$s/session_$s.nwb | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
for try in 1 2 3; do
  have=$(stat -L -f %z $nwb 2>/dev/null || echo 0)
  [ "$have" = "$want" ] && break
  curl -s -C - -o $nwb $BASE/session_$s/session_$s.nwb
done
have=$(stat -L -f %z $nwb 2>/dev/null || echo 0)
[ "$have" = "$want" ] || { echo "$s SIZE MISMATCH $have vs $want"; exit 1; }
$PY -I src/saturation/load_allen.py $nwb data/allen/units.csv data/allen/channels.csv results/saturation/dg_$s.npz > logs_local/load_$s.log 2>&1 \
  && echo "$s done $(tail -1 logs_local/load_$s.log)" || echo "$s LOAD FAILED"
