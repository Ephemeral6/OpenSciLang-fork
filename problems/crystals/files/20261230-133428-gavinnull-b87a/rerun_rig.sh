#!/bin/sh
# Rebuild rig and rerun every rigorous output (point certificates and Ewald controls) after the
# repair of rig.c (directed centre sums in the mean-value form; lower endpoints printed rounded down).
gcc -O2 -march=native -frounding-math -ffp-contract=off -o rig rig.c -lm
/usr/bin/time -f "%e s" ./rig box 0.943289360106799104 0.943289360106799104 1.886578720213598208 1.886578720213598208 0 0 0.5 0.5 0.5 0.5 1.456846272 1.456846272 > fcc_point_cert_final.txt 2>&1
sh ctrl1.sh > ctrl1_out.txt 2>&1
sh ctrl2.sh > ctrl2_out.txt 2>&1
sh obs0.sh > obs0_out.txt 2>&1
FBL=30000 sh t4.sh > t4_out.txt 2>&1
