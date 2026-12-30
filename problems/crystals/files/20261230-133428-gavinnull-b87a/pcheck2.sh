#!/bin/sh
# recompute the two other above-threshold climb end points of climb_fcc_out.txt with longer LPs
PY=${PY:-python3}
for L in "0.943769 1.887779 0.001712 0.496772 0.499733 1.456934" "0.941494 1.888186 0.002933 0.499238 0.499715 1.458805"; do
  echo "L = $L"; $PY pcheck.py $L
done
