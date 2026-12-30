#!/bin/sh
# second round of U2 runs (repair): whole S3, a third seed inside 8B_F,
# and bounded local refinements from the best points of outN/
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PY:-python3}
mkdir -p outU2
for s in 1 2 3; do timeout 5400 $PY searchN.py U2 0 $s > outU2/U2_W0_s$s.txt 2>&1 & done
timeout 5400 $PY searchN.py U2 8 3 > outU2/U2_W8_s3.txt 2>&1 &
# from outN/E_W0_s1.txt (corner (0.0457, 0.01713)) and outN/U2_W8_s1.txt (corner (0.01951, 0.0457))
timeout 5400 $PY u2local.py 0.91992233 1.96815468 0.00216046 0.47960485 0.47658367 0.47919484 0.54188017 0.50002011 0.51529158 0.49927975 0.54190357 0.50016147 > outU2/local_EW0s1.txt 2>&1 &
timeout 5400 $PY u2local.py 9.33272755e-01 1.96104611e+00 8.03507429e-04 4.86084832e-01 4.79236042e-01 4.79915989e-01 5.48305810e-01 5.00246559e-01 4.76982586e-01 5.00019848e-01 4.78359892e-01 4.99610802e-01 > outU2/local_U2W8s1.txt 2>&1 &
wait
