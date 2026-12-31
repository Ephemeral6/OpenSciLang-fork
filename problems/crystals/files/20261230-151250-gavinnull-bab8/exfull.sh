#!/bin/sh
# rerun every N_F-removed DE run of ex2.sh and ex3.sh (same seeds, same arguments) with the full-precision
# printing of the current explore.c, so that the maximisers' coordinates and N_F depth can be rechecked
cd "$(dirname "$0")"
gcc -O2 -o explore explore.c -lm || exit 1
{ for dw in 0.0005 0.02 0.05 0.1 0.2; do for s in 1 2 3; do echo "ex2 $s $dw"; done; done
  for s in 3 4 5; do echo "ex2 $s -1"; done
  for s in 11 12 13 14 15 16 17 18; do echo "ex3 $s 0.0005"; done; } |
  USENF=1 xargs -P 16 -n 3 sh -c 'timeout 1500 ./explore "$1" "$2" 4000 | sed "s/^/$0 /"' > exfull.txt
sort -k5 -n exfull.txt
