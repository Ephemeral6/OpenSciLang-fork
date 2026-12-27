#!/bin/sh
# Rerun of the points left unfinished when the earlier jobs were stopped.
# Point files (subsets of gamma.txt / conv.txt not finished before the interruption):
#   rg24_0..5.txt: the 9 missing gamma.txt points at m=24, split round-robin;
#   rc16_0..1.txt: the 5 missing conv.txt points at m=16;
#   rc24_0..4.txt: one point each: (1/4,0,0) (1/2,0,0) (1/2,1/2,0) (1/4,1/4,1/4) (1/2,1/2,1/2).
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 3000 ${PYTHON:-python}"
for i in 0 1 2 3 4 5; do
  $PY blochk.py . 24 --chain 4,12 --pts rg24_$i.txt --out gamma_m24_r$i.jsonl > log_rg24_$i.txt 2>&1 &
done
for i in 0 1; do
  $PY blochk.py . 16 --chain 4,8 --pts rc16_$i.txt --out conv_m16_r$i.jsonl > log_rc16_$i.txt 2>&1 &
done
for i in 0 1 2 3 4; do
  $PY blochk.py . 24 --chain 4,12 --pts rc24_$i.txt --out conv_m24_r$i.jsonl > log_rc24_$i.txt 2>&1 &
done
wait