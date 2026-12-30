#!/bin/sh
# Rebuild rig (which now also prints the exact penalty coefficients in hexadecimal) and rerun the two
# point certificates of evidence 3 (L_F and L_G); the other rigorous outputs do not use the box mode.
gcc -O2 -march=native -frounding-math -ffp-contract=off -o rig rig.c -lm
/usr/bin/time -f "%e s" ./rig box 0.943289360106799104 0.943289360106799104 1.886578720213598208 1.886578720213598208 0 0 0.5 0.5 0.5 0.5 1.456846272 1.456846272 > fcc_point_cert_final.txt 2>&1
FBL=30000 sh t4.sh > t4_out.txt 2>&1
