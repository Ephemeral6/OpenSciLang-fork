#!/bin/sh
# rigorous enclosures at L_F: S, X(g), X(2g) and X at the relaxed single-step point f*, with rigorous
# minimum squared distance and height of f* (lower bound of the unpenalised pair-decoupled bound S + 2 max X);
# then the same at L_G with f = (31/60, 5/12, 9/20); plus direct-sum controls
PY=${PY:-python3}
./rig pt 0.943289360106799104 1.886578720213598208 0 1/2 1/2 1.456846272 1/3 1/3 1/3 0.672432 0.672432 0.655141 2/3 2/3 2/3
./rig pt 1.0 1.6 0.2 0.3 0.3 1.5 31/60 5/12 9/20
for R in 20 35; do $PY direct.py 0.943289360106799104 1.886578720213598208 0 0.5 0.5 1.456846272 $R 0.672432 0.672432 0.655141; done
