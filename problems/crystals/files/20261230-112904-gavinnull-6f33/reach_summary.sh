#!/bin/bash
# summary of the reach runs of n3cert.py (12 slabs; L or U changed, other parameters as in the paper)
cd "$(dirname "$0")"
for f in reach_L0.615.txt reach_L0.618.txt reach_L0.619.txt reach_L061.txt reach_L060.txt reach_U095.txt reach_U0.96.txt reach_U0.97.txt reach_U0.98.txt reach_U0.99.txt reach_U100.txt reach_U110.txt; do
  echo "== $f"
  head -1 $f | sed 's/ +\/- [0-9.e-]*\]/]/g'
  grep -E "^slab|cS " $f | paste - - | awk '{print "  slab", $2, "b", $5, $NF, "cS", $(NF-6), $(NF-5), "cD", $(NF-3), $(NF-2)}'
  grep ALL $f
done
