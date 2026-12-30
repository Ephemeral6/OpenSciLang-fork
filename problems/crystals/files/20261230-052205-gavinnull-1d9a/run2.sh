#!/bin/bash
# commands used for the search outputs in this record (run after run.sh, which produced search_N4.txt and search_N2.txt)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PYTHON:-python3}
$PY controls.py > controls_out.txt 2>&1
timeout 3000 $PY search.py 3 0.62 0.90 400 20000 16 11 > search_N3.txt 2>&1
timeout 3000 $PY search.py 3 0.54 1.35 400 20000 16 12 > search_N3_wide.txt 2>&1
timeout 3000 $PY search.py 3 0.54 1.35 400 20000 16 15 0.6978 > search_N3_wide_sep.txt 2>&1
timeout 3000 $PY search.py 2 0.54 1.35 400 20000 16 16 > search_N2_wide.txt 2>&1
timeout 3000 $PY search.py 2 0.54 1.35 400 20000 16 17 0.72 > search_N2_wide_sep.txt 2>&1
