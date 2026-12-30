#!/bin/sh
# Final reruns with the attached sources (run in a directory containing all attachments).
PY=${PY:-python3}
gcc -O2 -march=native -frounding-math -ffp-contract=off -o rig rig.c -lm
gcc -O3 -march=native -o pnum pnum.c -lm
gcc -O3 -march=native -shared -fPIC -o plib.so plib.c -lm
# point certificate at L_F (exact FCC(110), d = 0.971230848; inputs enclosed outward by rig)
/usr/bin/time -f "%e s" ./rig box 0.943289360106799104 0.943289360106799104 1.886578720213598208 1.886578720213598208 0 0 0.5 0.5 0.5 0.5 1.456846272 1.456846272 > fcc_point_cert_final.txt 2>&1
sh local.sh > local_out.txt 2>&1
$PY plp.py 1 0.943289360106799104 1.886578720213598208 0 0.5 0.5 1.456846272 | tail -3 > plp_fcc_out.txt
for R in 7 20; do echo "R=$R: $(PRC=$R $PY fccchk.py)"; done > fccchk_out.txt
$PY pcheck.py 0.943381 1.883592 0.001602 0.502891 0.499905 1.458426 > pcheck_out.txt
