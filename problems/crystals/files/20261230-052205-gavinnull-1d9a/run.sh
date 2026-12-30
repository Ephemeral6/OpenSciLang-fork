#!/bin/bash
# commands actually used for the search outputs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PYTHON:-python3}
timeout 3000 $PY search.py 3 0.62 0.90 400 20000 16 11 > search_N3.txt 2>&1
timeout 3000 $PY search.py 3 0.54 1.35 400 20000 16 12 > search_N3_wide.txt 2>&1
timeout 3000 $PY search.py 4 0.62 0.90 200 10000 16 13 > search_N4.txt 2>&1
timeout 3000 $PY search.py 2 0.62 0.90 200 10000 16 14 > search_N2.txt 2>&1
