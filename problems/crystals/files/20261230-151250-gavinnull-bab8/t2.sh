#!/bin/sh
# concavity certificate of D around (g,g) on lattice boxes of several sizes
cd "$(dirname "$0")"
bx() { awk -v h=$2 -v s="$1" 'BEGIN{n=split(s,c," "); o=""; for(i=1;i<=6;i++){lo=c[i]-h; hi=c[i]+h; if(i==2&&lo<0)lo=0; o=o sprintf(" %.12f %.12f",lo,hi)}; print o}'; }
LF="0.971230848 0 1.373527837437 0.5 0.5 1.456846272"
NW="0.97057 0.0025 1.37648 0.4545 0.5 1.4557"
B2="0.95274 0 1.47648 0.5 0.5 1.42911"
for c in "$LF" "$NW" "$B2"; do for h in 0 0.01 0.02 0.04; do echo "== $c h=$h"; ./cov3 conc $(bx "$c" $h); done; done
