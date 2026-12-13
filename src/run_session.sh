#!/bin/zsh
# Run the full per-mouse pipeline on one Allen FC session NWB.
# Usage:  zsh src/run_session.sh data/raw/allen_fc/session_<id>.nwb
# Afterwards (once for all mice, in this order):
#   .venv/bin/python -I src/summarize.py            # per-mouse + group ceiling-vs-tax statistics
#   .venv/bin/python -I src/summarize_controls.py   # surrogate sweep + direct ceiling test
#   .venv/bin/python -I src/kappa_test.py           # zero-parameter closed-form test (needs the two above)
#   .venv/bin/python -I src/make_figures.py
set -e
cd "$(dirname "$0")/.."
PY=.venv/bin/python
F="$1"
SID=$(basename "$F" .nwb | sed 's/session_//')
for c in 0.8 0.1; do
  for s in all still; do
    $PY -I src/run_scaling.py "$F" --contrast $c --state $s --ref outside
    $PY -I src/run_scaling.py "$F" --contrast $c --state $s --ref nonvisual --no_shuf
    $PY -I src/run_scaling.py "$F" --contrast $c --state $s --ref complement --no_shuf
  done
done
for p in 0.3 0.1 0.05; do
  $PY -I src/run_scaling.py "$F" --contrast 0.8 --state all --ref outside --thin $p --no_shuf
done
$PY -I src/validate_cv.py "$F" > /dev/null
$PY -I src/noise_modes.py "$F" 0,1.11 > "results/${SID}_noise_modes.txt"
$PY -I src/complement_coupling.py "$F" > /dev/null
mkdir -p results/surrogate
$PY -I src/surrogate_control.py "$F" > "results/surrogate/${SID}_surrogate.txt"
for cfg in 2:100 2:120 1.11:100; do
  $PY -I src/ceiling_test.py "$F" --t1 ${cfg%%:*} --n ${cfg##*:} > /dev/null
done
echo "finished $SID"
