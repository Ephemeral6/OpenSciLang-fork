#!/bin/sh
# Controls (run from this directory after run.sh has compiled ./smallgap).
cd "$(dirname "$0")" || exit 1
PY=${PY:-python3}
# negative control: threshold 16.45 lies below -2E = 16.4552 of a real crystal in this box -> must FAIL
timeout 500 ./smallgap box 1.19 1.22 1.19 1.22 0 0.01 0.53 0.54 0.55 0.565 20 16.45 > neg_out.txt &
# same box at the real threshold -> no failure
timeout 500 ./smallgap box 1.19 1.22 1.19 1.22 0 0.01 0.53 0.54 0.55 0.565 40 17.222 > pos_out.txt &
# direct 3D sums of random reduced admissible crystals versus the bound on a 1e-9 box
timeout 550 $PY control.py 300 1 > control_out.txt 2>&1 &
wait
