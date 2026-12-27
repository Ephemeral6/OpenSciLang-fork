#!/bin/sh
# Complex Bloch scan of the curved Weaire-Phelan foam (fixed cube, fixed topology).
# Run from a directory containing blochk.py, supercell_k.py and wpmesh.py
# (wpmesh.py = attachment of kelvin-double-bloch).  Single-threaded jobs.
# blochk_v1.py: version used for this batch (lambda_1 and inertia counts as in v2).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="timeout 3600 ${PYTHON:-python}"
for i in 0 1 2 3; do
  $PY blochk_v1.py . 8 --chain 4 --den 1-12 --chunk $i/4 --out den12_m8_$i.jsonl > log_den12_m8_$i.txt 2>&1 &
done
for i in 0 1 2; do
  $PY blochk_v1.py . 12 --chain 4 --den 1-8 --chunk $i/3 --out den8_m12_$i.jsonl > log_den8_m12_$i.txt 2>&1 &
  $PY blochk_v1.py . 12 --chain 4 --path 16 --chunk $i/3 --out path_m12_$i.jsonl > log_path_m12_$i.txt 2>&1 &
done
$PY blochk_v1.py . 4 --den 1-12 --out den12_m4flat.jsonl > log_den12_m4flat.txt 2>&1 &
( $PY supercell_k.py . 2 3; $PY supercell_k.py . 1 4; $PY supercell_k.py . 1 6 ) > supercell_k.log 2>&1 &
wait
