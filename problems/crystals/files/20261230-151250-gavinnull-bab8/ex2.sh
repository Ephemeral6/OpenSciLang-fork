#!/bin/sh
# numerics: DE sup of -2E over S3 with dist(L,W) >= DW, N_F excluded (USENF=1) or not
cd "$(dirname "$0")"
gcc -O2 -o explore explore.c -lm || exit 1
./explore pt 0.94200 1.89467 0.00000 0.54550 0.50000 1.45566 0.333333333333 0.333333333333 0.333333333333 0.333333333333 0.333333333333 0.333333333333
for dw in 0.0005 0.02 0.05 0.1 0.2; do for s in 1 2 3; do echo "$s $dw"; done; done |
  USENF=1 xargs -P 15 -n 2 sh -c 'timeout 1200 ./explore "$0" "$1" 4000' > ex2.txt
for s in 3 4 5; do echo "$s -1"; done | USENF=1 xargs -P 3 -n 2 sh -c 'timeout 1200 ./explore "$0" "$1" 4000' >> ex2.txt
sort -k4 -n ex2.txt
