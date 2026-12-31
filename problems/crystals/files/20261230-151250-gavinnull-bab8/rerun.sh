#!/bin/sh
# regenerate the remaining outputs with the final programs
cd "$(dirname "$0")"
gcc -O2 -o explore explore.c -lm && gcc -O2 -ffp-contract=off -o cov3 cov3.c -lm || exit 1
sh ex1.sh > ex1_sorted.txt 2>&1 &
( sh t1.sh > t1_out.txt 2>&1; sh t2.sh > t2_out.txt 2>&1
  for a in "0.971230848 0 1.373527837437 0.5 0.5 1.456846272 0 0 0" "0.971230848 0 1.373527837437 0.5 0.5 1.456846272 0.3333333333333333 0.3333333333333333 0.3333333333333333" "1.0 0.2 1.4 0.3 0.3 1.6 0.25 0.375 0.40625"; do echo "== ctrl $a"; ./cov3 ctrl $a; done > ctrl_out.txt 2>&1 ) &
OMP_NUM_THREADS=1 ${PY:-python3} hess.py > hess_out.txt 2>&1 &
wait
echo done > rerun.done
