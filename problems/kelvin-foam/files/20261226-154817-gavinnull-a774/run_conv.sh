#!/bin/sh
# Mesh convergence at ten zone points (m=16, 24) and a three-band path at m=8.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 5400 ${PYTHON:-python}"
$PY blochk.py . 16 --chain 4,8 --pts conv.txt --out conv_m16.jsonl > log_conv_m16.txt 2>&1 &
for i in 0 1; do
  $PY blochk.py . 24 --chain 4,12 --pts conv.txt --chunk $i/2 --out conv_m24_$i.jsonl > log_conv_m24_$i.txt 2>&1 &
done
$PY blochk.py . 8 --chain 4 --path 16 --out path3_m8.jsonl > log_path3_m8.txt 2>&1 &
wait