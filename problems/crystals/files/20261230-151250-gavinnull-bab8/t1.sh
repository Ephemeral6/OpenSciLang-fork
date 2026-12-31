#!/bin/sh
# timing / tightness tests of single lattice boxes
cd "$(dirname "$0")"
box() { # centre(6) halfwidth
  c="$1"; h=$2; set -- $c
  echo "./cov3 box $(awk -v a=$1 -v b=$2 -v c=$3 -v d=$4 -v e=$5 -v f=$6 -v h=$h 'BEGIN{printf "%.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f", a-h,a+h,b-h,b+h,c-h,c+h,d-h,d+h,e-h,e+h,f-h,f+h}')"
}
FAR="1.0 0.2 1.4 0.3 0.3 1.6"
NW="0.97057 0.0025 1.37648 0.4545 0.5 1.4557"
for h in 0 0.005 0.01 0.02; do echo "FAR h=$h"; timeout 300 $(box "$FAR" $h); done
for h in 0 0.0025 0.005; do echo "NW h=$h"; VERB=1 timeout 300 $(box "$NW" $h) 2>&1 | tail -3; done
echo "== node-bound diagnostics at FAR h=0 (VERB=2)"; VERB=2 timeout 100 ./cov3 box 1 1 0.2 0.2 1.4 1.4 0.3 0.3 0.3 0.3 1.6 1.6 2>&1 | head -16
