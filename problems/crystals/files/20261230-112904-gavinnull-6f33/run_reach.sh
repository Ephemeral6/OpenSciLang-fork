#!/bin/bash
# how far the same estimates reach in L and U (12 slabs); each passing run is itself a certificate
cd "$(dirname "$0")"
PY=${PY:-python3}
for L in 0.615 0.618 0.619; do
  ( timeout 1200 $PY n3cert.py 0.855 1.032 $L 0.90 12 24 96 6 30 0.006 0.02 0.02 > reach_L$L.txt 2>&1 ) &
done
for U in 0.96 0.97 0.98 0.99; do
  ( timeout 1200 $PY n3cert.py 0.855 1.032 0.62 $U 12 24 96 6 30 0.006 0.02 0.02 > reach_U$U.txt 2>&1 ) &
done
wait
for f in reach_*.txt; do echo "$f $(grep -c 'pass True' $f)/$(grep -c 'pass ' $f) $(grep 'ALL' $f)"; done
