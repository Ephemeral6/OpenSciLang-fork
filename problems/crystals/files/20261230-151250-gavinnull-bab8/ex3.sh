#!/bin/sh
# more DE seeds: sup of -2E outside W, without (USENF=0) and with (USENF=1) N_F excluded
cd "$(dirname "$0")"
for s in 11 12 13 14 15 16 17 18; do echo "0 $s 0.0005"; echo "1 $s 0.0005"; done |
  xargs -P 16 -n 3 sh -c 'USENF=$0 timeout 1500 ./explore "$1" "$2" 4000 | sed "s/^/NF=$0 /"' > ex3.txt
sort -k5 -n ex3.txt | cut -c1-200
