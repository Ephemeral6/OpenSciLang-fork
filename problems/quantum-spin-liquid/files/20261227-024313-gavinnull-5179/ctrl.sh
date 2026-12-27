#!/bin/bash
# controls on small cylinders: all sectors of the C code vs. the unsymmetrized Python reference
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
gcc -O3 -march=native -fopenmp -o ed48 ed48.c -lm || exit 1
mkdir -p ctrl
# afterwards (output: ctrl_summary.txt): python3 ctrlcmp.py ctrl 4 8; python3 ctrlcmp.py ctrl 6 8;
# second 4x6 reference with k=30 (below), compared via a directory ctrl30 holding links to ctrl/[ae]6_* and r6.txt -> ../ctrl/r6k30.txt:
# python3 ctrlcmp.py ctrl30 6 8
for LX in 4 6; do
  N=$((4*LX)); NUP=$((N/2)); g=0.5
  out=ctrl/c$LX.txt; : > $out
  for sT in 1 -1; do for sRy in 1 -1; do for sRx in 1 -1; do for sF in 1 -1; do
    ./ed48 $LX $NUP A $sT $sRy $sRx $sF -- 400 4 1e-12 1 ctrl/a${LX}_${sT}_${sRy}_${sRx}_${sF} $g | sed "s/^/A $sT $sRy $sRx $sF | /" >> $out
  done; done; done; done
  for sRy in 1 -1; do for sRx in 1 -1; do for sF in 1 -1; do
    ./ed48 $LX $NUP E $sRy $sRx $sF -- 400 4 1e-12 1 ctrl/e${LX}_${sRy}_${sRx}_${sF} $g | sed "s/^/E 0 $sRy $sRx $sF | /" >> $out
  done; done; done
  timeout 3000 python3 -I ref.py $LX $NUP $g 24 > ctrl/r$LX.txt
  DUPBOND=1 ./ed48 $LX $NUP A 1 1 1 1 -- 400 2 1e-12 1 ctrl/dup$LX $g > ctrl/dup$LX.txt
  timeout 3000 python3 -I ref.py $LX $NUP $g 4 dup > ctrl/rdup$LX.txt
done
timeout 3000 python3 -I ref.py 6 12 0.5 30 > ctrl/r6k30.txt
echo done
