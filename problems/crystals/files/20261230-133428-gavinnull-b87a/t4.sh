#!/bin/sh
# diagnostics on one generic L-box (outside W): f-box limit 30000 per maximisation, with/without penalty
B1="0.99 1.01 1.59 1.61 0.19 0.21 0.29 0.31 0.29 0.31 1.49 1.51"
B0="1.0 1.0 1.6 1.6 0.2 0.2 0.3 0.3 0.3 0.3 1.5 1.5"
echo "== point, pen=0"; FBL=30000 NOPEN=1 /usr/bin/time -f "%e s" ./rig box $B0
echo "== point, LP-like pen"; FBL=30000 /usr/bin/time -f "%e s" ./rig box $B0
echo "== r=0.01, pen=0"; FBL=30000 NOPEN=1 /usr/bin/time -f "%e s" ./rig box $B1
