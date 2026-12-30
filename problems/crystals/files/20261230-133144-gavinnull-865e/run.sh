#!/bin/sh
# Commands used for this record (PY = python with numpy and scipy).
# post3.py needs the topic tool next to it:  cp ../../tools/crystal.py .
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
# global search: 100k starts (rc1 = 3, window 0.05), 200k starts (rc1 = 3, window 0.5), 100k starts (rc1 = 4.5, window 0.5)
timeout 10800 $PY -u search3g.py 100000 11 16 run11.json > run11.log 2>&1
timeout 5400 $PY -u search3g.py 200000 21 15 run21.json 3.0 0.5 > run21.log 2>&1
timeout 5400 $PY -u search3g.py 100000 22 16 run22.json 4.5 0.5 > run22.log 2>&1
for r in run11 run21 run22; do $PY post3.py $r.json 4 > ${r}_post.txt; done
# Ewald energy of every stage-2 cell (19 in total, about 10 s, run on a PC)
$PY post3_all.py crystal.py run11.json run21.json run22.json > post3_all_out.txt
# checks of the separable majorant (2f9c) and the three-step comparison (6f33), single process
timeout 7200 $PY -u n3checks.py 300 5 > n3checks_out.txt 2>&1
# size of the Fourier corrections omitted by n3checks.py (about 20 s, run on a PC)
$PY fourier_bound.py > fourier_bound_out.txt
# the same with the full kernel for comparison (B) (about 3 s, run on a PC)
$PY fourier_bound_B.py > fourier_bound_B_out.txt
# minimum of E with one gap outside [0.62, 0.90], 16 processes
timeout 7200 $PY -u n3region.py 16 > n3region_out.txt 2>&1
