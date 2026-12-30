#!/bin/sh
# B at FCC + delta along each Bai lattice coordinate
F="0.943289 1.886578 0 0.5 0.5 1.456846"
for k in 1 2 3 4 5 6; do
  for d in -0.02 -0.01 0.01 0.02; do
    L=$(echo $F | awk -v k=$k -v d=$d '{for(i=1;i<=6;i++){x=$i; if(i==k)x=x+d; printf "%.6f ", x}}')
    echo "k=$k d=$d : $(./pnum eval $L | tail -2 | head -1)"
  done
done
