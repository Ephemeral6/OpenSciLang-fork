#!/bin/sh
# numerical landscape runs (each single-threaded; 12 + 4 processes)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PY:-python3}
T=${1:-1}
mkdir -p out
for k in 0 1 2 3 4 5 6 7 8 9 10 11; do
  timeout 3000 $PY search3.py face $T 1 7 $k > out/face_T${T}_k$k.txt 2>&1 &
done
for s in 1 2 3 4; do
  timeout 3000 $PY search3.py far $T 1 $s > out/far_r${T}_s$s.txt 2>&1 &
done
wait
