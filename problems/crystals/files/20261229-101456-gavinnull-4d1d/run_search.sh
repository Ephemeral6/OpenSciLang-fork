#!/bin/bash
# Numerical multistart searches (16 worker processes); Ewald cube K=4 during search.
# Run from this directory:  bash run_search.sh   (PY defaults to python3)
cd "$(dirname "$0")"
PY=${PY:-python3}
export EWALD_K=4
for spec in "F 4000" "R 2000" "V=1.0 1000" "V=1.05 1000" "V=1.07 1000" "V=1.08 1000"; do
  set -- $spec
  start=$(date +%s)
  timeout 1500 $PY globalsearch.py $1 $2 11 > search_$1.txt 2>&1
  echo "elapsed $(( $(date +%s) - start )) s" >> search_$1.txt
done
