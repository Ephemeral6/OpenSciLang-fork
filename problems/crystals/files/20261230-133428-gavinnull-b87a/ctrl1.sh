#!/bin/sh
# control: rigorous Ewald enclosures vs brute-force direct sums (run in the attachment directory after
# run_final.sh has compiled rig). L_F = FCC(110) with d = 0.971230848: (d^2, 2d^2, 0, 1/2, 1/2, 3d/2), exact decimals.
PY=${PY:-python3}
./rig pt 0.95 1.8 0.13 0.3 0.6 1.6 1/3 1/3 1/3 0.21 0.57 0.4 0.5 0.1 0.25
for R in 20 35; do $PY direct.py 0.95 1.8 0.13 0.3 0.6 1.6 $R 0.3333333333333333 0.3333333333333333 0.3333333333333333; done
./rig pt 0.943289360106799104 1.886578720213598208 0 1/2 1/2 1.456846272 1/3 1/3 1/3
for R in 20 35; do $PY direct.py 0.943289360106799104 1.886578720213598208 0 0.5 0.5 1.456846272 $R 0.3333333333333333 0.3333333333333333 0.3333333333333333; done
