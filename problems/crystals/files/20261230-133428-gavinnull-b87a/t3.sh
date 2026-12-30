#!/bin/sh
# timing on generic L-boxes outside W
bx() { awk -v r=$1 -v a=$2 -v b=$3 -v m=$4 -v s=$5 -v t=$6 -v h=$7 'BEGIN{ml=m-r; if(ml<0)ml=0; printf "%f %f %f %f %f %f %f %f %f %f %f %f", a-r,a+r,b-r,b+r,ml,m+r,s-r,s+r,t-r,t+r,h-r,h+r}'; }
for r in 0.01 0.03; do
echo "== generic 1 r=$r"; /usr/bin/time -f "%e s" ./rig box $(bx $r 1.0 1.6 0.2 0.3 0.3 1.5)
echo "== generic 2 r=$r"; /usr/bin/time -f "%e s" ./rig box $(bx $r 1.2 1.5 0.1 0.7 0.2 1.2)
echo "== near W r=$r"; /usr/bin/time -f "%e s" ./rig box $(bx $r 1.03 1.95 0.02 0.5 0.5 1.45)
done
