#!/bin/bash
# wait for dg_<sid>.npz, then: Plan C reproduction (+curves), simulation (20 reps), alignment (10 partitions)
s=$1; PY=${PY:-python3}
cd "$(dirname "$0")"
until [ -s results/saturation/dg_$s.npz ] || grep -q "^$s \(SIZE\|LOAD\)" logs_local/download_all.log 2>/dev/null; do sleep 20; done
[ -s results/saturation/dg_$s.npz ] || { echo "$s NO DATA"; exit 1; }
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2
$PY -I src/prof/repro_c.py $s > logs_local/repro_$s.log 2>&1
$PY -I src/prof/sim_curves.py $s 20 > logs_local/sim_$s.log 2>&1
$PY -I src/prof/align_sat.py $s 10 5 > logs_local/align_$s.log 2>&1
echo "$s analysed: $(tail -c 120 logs_local/repro_$s.log | tr -d '\n')"
