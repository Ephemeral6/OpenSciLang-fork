#!/bin/sh
# Small-k points along [100], [110], [111] (acoustic branches near Gamma).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 5400 ${PYTHON:-python}"
$PY blochk.py . 12 --chain 4 --pts gamma.txt --out gamma_m12.jsonl > log_gamma_m12.txt 2>&1 &
for i in 0 1; do
  $PY blochk.py . 24 --chain 4,12 --pts gamma.txt --chunk $i/2 --out gamma_m24_$i.jsonl > log_gamma_m24_$i.txt 2>&1 &
done
wait
