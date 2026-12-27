#!/bin/bash
# runs all MC jobs, 16 at a time
cd "$(dirname "$0")"   # run in the directory with mc (compiled mc.c), the input xyz files and water.py
mkdir -p runs
for s in tip4p:tip4p-n90 tip4p:tip4p-n90-ice tip4p:tip4p-n90-ice-baseline tip4p-ice:tip4p-ice-n90 tip4p-ice:tip4p-ice-n90-ice; do
  m=${s%%:*}; f=${s#*:}
  for T in 5 10 20 30 40 50 60 70 80 90 100 110 120 130 140 150 170 200; do
    for seed in 1 2; do
      echo "$m $f $T $seed"
    done
  done
done | xargs -P 16 -L 1 bash -c './mc $0 $1.xyz $2 $3 30000 300000 100 5 runs/$1-T$2-s$3 > runs/$1-T$2-s$3.out'
echo done > runs/ALLDONE