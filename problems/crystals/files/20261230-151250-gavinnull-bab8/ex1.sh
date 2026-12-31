#!/bin/sh
# numerics: DE maximisation of -2E over S3 with L at sup-distance >= DW from W
cd "$(dirname "$0")"
for dw in 0.0005 0.01 0.02 0.05 0.1 0.2 0.4; do for s in 1 2; do echo "$s $dw"; done; done |
  xargs -P 14 -n 2 sh -c 'timeout 900 ./explore "$0" "$1" 3000' > ex1.txt
sort -k4 -n ex1.txt
