#!/bin/sh
# Commands used for this record (PY = python with numpy 2.x and python-flint 0.9.0).
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# main certificates: local threshold 8.63, 8.62, 8.615, 8.614 (each ~400 s on 14 processes)
LOCAL_THR=8.63  $PY cover6_n3.py bfs 14 12 2000000000 > run_8.63.txt 2>&1
for T in 8.62 8.615; do LOCAL_THR=$T $PY cover6_n3.py bfs 14 12 150000000 > run_$T.txt 2>&1; done
# 8.614 passes; 8.613 is the negative control (below the zero-width bound at the FCC point);
# the 8.613 run was stopped by hand after its depth-75 line (1844 s)
for T in 8.614 8.613; do LOCAL_THR=$T timeout 40m $PY cover6_n3.py bfs 14 12 40000000 > run_$T.txt 2>&1; done
# float (non-rigorous) supremum of B over local steps with h in [0.62,0.90]
$PY b_sup.py 8 1 > b_sup_out.txt 2>&1
