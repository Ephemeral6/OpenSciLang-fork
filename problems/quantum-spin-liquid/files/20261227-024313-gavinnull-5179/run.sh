#!/bin/bash
# Exact commands used for the 4x8 cylinder (16 OpenMP threads, single-threaded BLAS).
# Each ed48 call builds one symmetry sector once and runs one Lanczos per listed g;
# alpha/beta go to <prefix>_g<g>.ab, read by cw.py / levels.py / crossings.py.
set -e
gcc -O3 -march=native -fopenmp -o ed48 ed48.c -lm
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1
mkdir -p sv pr
# 1. survey of all sectors at g=0.30, 0.45 and later at the two roots g=0.2725, 0.4742
#    S^z=0 (NUP=16): 16 A sectors (sT sRy sRx sF) + 4 E sectors (sRy=+1, sRx, sF); S^z=2 (NUP=18): 8 A + 2 E
for G in "0.30 0.45" "0.2725 0.4742"; do
  for sT in 1 -1; do for sRy in 1 -1; do for sRx in 1 -1; do
    for sF in 1 -1; do ./ed48 8 16 A $sT $sRy $sRx $sF -- 160 3 1e-11 1 sv/n16_A_${sT}_${sRy}_${sRx}_${sF} $G; done
    ./ed48 8 18 A $sT $sRy $sRx 0 -- 160 2 1e-11 1 sv/n18_A_${sT}_${sRy}_${sRx}_0 $G
  done; done; done
  for sRx in 1 -1; do
    for sF in 1 -1; do ./ed48 8 16 E 1 $sRx $sF -- 160 3 1e-11 1 sv/n16_E_1_${sRx}_${sF} $G; done
    ./ed48 8 18 E 1 $sRx 0 -- 160 2 1e-11 1 sv/n18_E_1_${sRx}_0 $G
  done
done
# 2. precise levels in the three sectors carrying E_0*, E_2 and E_1 (rounds 1-4)
./ed48 8 16 A 1 1 1 1 -- 500 3 1e-12 7 pr/s0 0.20 0.23 0.26 0.29 0.45 0.47 0.49 0.51
./ed48 8 18 A 1 1 1 0 -- 500 2 1e-12 7 pr/s2 0.20 0.23 0.26 0.29
./ed48 8 16 A -1 1 -1 -1 -- 500 2 1e-12 7 pr/s1 0.45 0.47 0.49 0.51
./ed48 8 16 A 1 1 1 1 -- 600 4 1e-12 7 pr/s0 0.265 0.27 0.275 0.28 0.285 0.473 0.475
./ed48 8 18 A 1 1 1 0 -- 500 2 1e-12 7 pr/s2 0.265 0.27 0.275 0.28 0.285
./ed48 8 16 A -1 1 -1 -1 -- 500 2 1e-12 7 pr/s1 0.473 0.475
./ed48 8 16 A 1 1 1 1 -- 600 4 1e-12 7 pr/s0 0.272449 0.272453 0.474182 0.474186
./ed48 8 18 A 1 1 1 0 -- 500 2 1e-12 7 pr/s2 0.272449 0.272453
./ed48 8 16 A -1 1 -1 -1 -- 500 2 1e-12 7 pr/s1 0.474182 0.474186
./ed48 8 16 A 1 1 1 1 -- 600 4 1e-12 7 pr/s0 0.272492 0.272497
./ed48 8 18 A 1 1 1 0 -- 500 2 1e-12 7 pr/s2 0.272492 0.272497
# 3. analysis
for g in 0.30 0.45 0.2725 0.4742; do python3 levels.py sv $g; done > levels.txt
python3 crossings.py pr > crossings.txt
python3 conv.py pr > conv.txt
# compare.py takes the two interpolation roots printed at the end of crossings.txt, rounded to 6 digits
python3 compare.py 0.272494 0.474184 > compare.txt
# 4. S^z=3 check at the Q_4 bracket (sz3.sh), then: python3 cw.py sz3/*.ab > sz3.txt
