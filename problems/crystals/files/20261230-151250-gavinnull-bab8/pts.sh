#!/bin/sh
# rigorous point certificates (cov3 pt) at the DE maximisers of ex1, moved 1e-5 beyond each threshold t
cd "$(dirname "$0")"
gcc -O2 -ffp-contract=off -o cov3 cov3.c -lm || exit 1
g=0.3333333333333333
run() { # a b m s1 s2 H f1(3) f2(3) t
  p=$(awk -v a=$1 -v b=$2 -v m=$3 'BEGIN{ux=sqrt(a); vx=m/ux; vy=sqrt(b-m*m/a); printf "%.12f %.12f %.12f", ux, vx, vy}')
  echo "== L=($1 $2 $3 $4 $5 $6) f1=($7 $8 $9) f2=(${10} ${11} ${12}) t=${13}"
  ./cov3 pt $p $4 $5 $6 $7 $8 $9 ${10} ${11} ${12} ${13}
}
run 0.94200 1.89467 0.00000 0.54551 0.50000 1.45566 $g $g $g $g $g $g 0.0005
run 0.94142 1.89832 0.00000 0.44499 0.50000 1.45512 $g $g $g $g $g $g 0.01
run 0.94072 1.90286 0.00000 0.43499 0.50000 1.45444 $g $g $g $g $g $g 0.02
run 0.92196 2.03001 0.00000 0.50000 0.50000 1.44028 $g $g $g $g $g $g 0.05
run 0.91643 2.08001 0.00000 0.50000 0.50000 1.43596 $g $g $g $g $g $g 0.1
run 0.90771 2.18001 0.00000 0.50000 0.50000 1.42911 $g $g $g $g $g $g 0.2
run 0.90994 2.34483 0.13083 0.05499 0.44472 1.36819 $g $g $g $g $g $g 0.4
# FCC itself (L_F, inside W) as control: expect -2E in [17.2203993081, 17.2204338976] (0691)
d=0.971230848
echo "== control L_F"; ./cov3 pt $d 0 $(awk -v d=$d 'BEGIN{printf "%.12f", sqrt(2)*d}') 0.5 0.5 $(awk -v d=$d 'BEGIN{printf "%.12f", 1.5*d}') $g $g $g $g $g $g -1
