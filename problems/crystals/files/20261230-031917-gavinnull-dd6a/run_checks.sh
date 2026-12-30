#!/bin/bash
# float controls (not part of the proof)
# usage: [PYTHON=python3] bash run_checks.sh
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
PY=${PYTHON:-python3}
timeout 600 "$PY" -u check_lat.py > check_lat_out.txt
for h in 10 12; do
  for qs in 50 200; do
    timeout 900 "$PY" -u check_gh.py $h $qs > gh_${h}_${qs}.txt
  done
done
wc -l gh_*.txt check_lat_out.txt
