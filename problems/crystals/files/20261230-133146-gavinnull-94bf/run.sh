#!/bin/sh
# Commands used for this record (PY = python with numpy 2.x, scipy, python-flint 0.9.0, mpmath).
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BOX=0.71875,2,2,0.71875,0.71875,0.71875:3,3,6,8,8,8      # a,b in [.,3], b >= 2, c <= 6, d,e,f <= 8
# main certificate: thresholds of 0d11/2f9c (8.611 for h in [0.62,0.90], 8.571 otherwise) on b in [2,3]
BOX=$BOX $PY cover6_wide.py bfs 12 12 400000000 > run_main.txt 2>&1
# one uniform threshold for the whole region
BOX=$BOX UNIF_THR=8.2 timeout 50m $PY cover6_wide.py bfs 12 12 60000000 > run_unif_8.2.txt 2>&1
BOX=$BOX UNIF_THR=8.1 timeout 50m $PY cover6_wide.py bfs 12 12 60000000 > run_unif_8.1.txt 2>&1   # stopped by hand at depth 56
# negative control: 8.06 is below the float supremum 8.066 of B on the region
BOX=$BOX UNIF_THR=8.06 timeout 30m $PY cover6_wide.py bfs 12 12 8000000 > run_unif_8.06_neg.txt 2>&1
# float controls (not part of the proof)
$PY control_wide.py 300 1 > control_wide_out.txt 2>&1
$PY b_sup_wide.py 24 1 2.95 > b_sup_wide_out.txt 2>&1
# per-atom obstruction for the wide case of 497a: numerical search, then exact point certificates
for B in 2.0 2.4 2.7; do $PY search3b.py wide $B 24 1 > s3b_wide_$B.txt 2>&1; done
for B in 2.2 2.3; do for s in 1 2; do $PY search3b.py wide $B 24 $s > s3b_wide_${B}_$s.txt 2>&1; done; done
for B in 2.4 2.5 2.6 2.7 2.8; do $PY search3b.py wide $B 24 2 > s3b_wide_${B}_2.txt 2>&1; done
for B in 2.6 2.8; do $PY search3b.py wide $B 24 1 > s3b_wide_${B}_1.txt 2>&1; done
# x_W*.txt hold the 'x=' line of the best end point of s3b_wide_2.0.txt, s3b_wide_2.3_1.txt, s3b_wide_2.5_2.txt
$PY cert_point.py x_W18.59.txt 6 > cert_W18.59.txt 2>&1
$PY cert_point.py x_W17.68.txt 6 > cert_W17.68.txt 2>&1
$PY cert_point.py x_W17.34.txt 6 > cert_W17.34.txt 2>&1
$PY b_lower_point.py 16 16 > b_lower_point_out.txt 2>&1
