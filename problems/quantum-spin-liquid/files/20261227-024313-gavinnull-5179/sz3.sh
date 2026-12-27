#!/bin/bash
# S^z=3 (NUP=19) check at the Q_4 bracket: lowest level of every sector (8 A + 2 E)
cd "$(dirname "$0")"
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1
mkdir -p sz3
for sT in 1 -1; do for sRy in 1 -1; do for sRx in 1 -1; do
  ./ed48 8 19 A $sT $sRy $sRx 0 -- 300 1 1e-10 1 sz3/n19_A_${sT}_${sRy}_${sRx}_0 0.272492 0.272497
done; done; done
for sRx in 1 -1; do ./ed48 8 19 E 1 $sRx 0 -- 300 1 1e-10 1 sz3/n19_E_1_${sRx}_0 0.272492 0.272497; done
echo done