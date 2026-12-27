#!/bin/bash
# quench the saved snapshots (T >= 50 K) of all runs, 8 at a time
cd "$(dirname "$0")"   # run in the directory with mc (compiled mc.c), the input xyz files and water.py
mkdir -p quench
for f in runs/*.snap.xyz; do
  b=$(basename $f .snap.xyz); T=$(echo $b | sed 's/.*-T\([0-9]*\)-s.*/\1/')
  [ $T -lt 50 ] && continue
  s=${b%-T*}; m=tip4p; case $s in tip4p-ice-*) m=tip4p-ice;; esac
  E0=$(awk '{for(i=1;i<=NF;i++) if($i=="E0") print $(i+1)}' runs/$b.out)
  echo "$m $E0 $f $b"
done | xargs -P 8 -L 1 bash -c 'python3 quench.py water.py $0 $1 $2 > quench/$3.txt'
echo done > quench/ALLDONE