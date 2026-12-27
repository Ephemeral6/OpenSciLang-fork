#!/bin/bash
# Run from a directory containing myflip.py, water.py (problems/ice/tools/water.py) and start/ with the two f546 r2 files.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p out
for s in 1 2 3 4 5 6; do
  setsid nohup timeout 2700 python -I myflip.py start/n150-ice-B-s2.xyz out/ice-s$s $s 2400 ice > out/ice-s$s.log 2>&1 < /dev/null &
  setsid nohup timeout 2700 python -I myflip.py start/n150-noice-A-s2.xyz out/noice-s$s $s 2400 noice > out/noice-s$s.log 2>&1 < /dev/null &
done
