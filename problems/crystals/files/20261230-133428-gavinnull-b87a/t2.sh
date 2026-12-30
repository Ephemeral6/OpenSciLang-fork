#!/bin/sh
# timing: FCC point, small excised box, and two generic boxes
bx() { awk -v r=$1 -v a=$2 -v b=$3 -v m=$4 -v s=$5 -v t=$6 -v h=$7 'BEGIN{ml=m-r; if(ml<0)ml=0; printf "%f %f %f %f %f %f %f %f %f %f %f %f", a-r,a+r,b-r,b+r,ml,m+r,s-r,s+r,t-r,t+r,h-r,h+r}'; }
/usr/bin/time -f "%e s" ./rig box 0.943289360106799104 0.943289360106799104 1.886578720213598208 1.886578720213598208 0 0 0.5 0.5 0.5 0.5 1.456846272 1.456846272
echo "== FCC r=0.002 excl"; /usr/bin/time -f "%e s" ./rig box $(bx 0.002 0.943289 1.886578 0 0.5 0.5 1.456846) 0.0228495 0.045699
echo "== generic 1"; /usr/bin/time -f "%e s" ./rig box $(bx 0.01 1.0 1.6 0.2 0.3 0.3 1.5)
echo "== generic 2 (near FCC, sigma~0.03)"; /usr/bin/time -f "%e s" ./rig box $(bx 0.005 0.97 1.95 0.02 0.47 0.52 1.50)
