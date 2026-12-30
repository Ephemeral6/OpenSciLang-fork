#!/bin/bash
# usage: [PYTHON=python3] bash runbnb.sh NPROC NSHARD SHARD TIMELIMIT OUT DEPTH
set -euo pipefail
[ $# -eq 6 ] || { echo "usage: runbnb.sh NPROC NSHARD SHARD TIMELIMIT OUT DEPTH" >&2; exit 2; }
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
export MALLOC_MMAP_THRESHOLD_=2000000000 MALLOC_TRIM_THRESHOLD_=4000000000 MALLOC_TOP_PAD_=200000000
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup timeout "$4" "$PY" -u bnb.py "$1" "$2" "$3" "$6" > "$5" 2>&1 &
echo started
