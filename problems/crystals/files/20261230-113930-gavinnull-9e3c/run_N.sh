#!/bin/sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PY:-python3}
mkdir -p outN
for W in 8 0; do for s in 1 2 3; do
  timeout 5400 $PY searchN.py E $W $s > outN/E_W${W}_s$s.txt 2>&1 &
done; done
for s in 1 2; do timeout 5400 $PY searchN.py U2 8 $s > outN/U2_W8_s$s.txt 2>&1 & done
wait
