#!/bin/sh
# Commands used for the outputs in this directory (remote server, CPU only).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=${PY:-python3}
# proof, wide case (b >= 2.95) and threshold trials
$PY compact3.py wide 2.95 > wide_2.95.txt
$PY compact3.py wide 2.9 > thr_wide_2.9.txt
$PY compact3.py wide 1.88 > neg_wide_1.88.txt          # negative control (FCC (110) writing b ~ 1.887)
# proof, tall case (b < 2.95, some layer gap >= 1.3); progress lines go to the log
$PY compact3.py tall 2.95 1.3 --procs 15 > tall_1.3.txt 2> tall_1.3.log
$PY compact3.py tall 2.95 1.2 --procs 5 > thr_tall_1.2.txt   # earlier version, see record
$PY compact3.py tall 2.95 1.5 --procs 5 > thr_tall_1.5.txt
# second arithmetic (Arb): all wide boxes, the worst tall boxes
$PY arb_wide_all.py 2.95 8 > arb_wide_all.txt
$PY recheck_arb.py wide 2.95 57/64 115/128 > arb_wide.txt
$PY recheck_arb.py wide 2.95 6 inf >> arb_wide.txt
$PY recheck_arb.py tall 1.3 0.9375 0.953125 2.28125 2.3125 0.357421875 0.4765625 > arb_tall_worst.txt
$PY arb_tall_top.py tall_1.3.txt 13/10 8 > arb_tall_top.txt
# controls (float, not part of the proof)
$PY negtall.py > negtall_out.txt
$PY controls3.py 2.95 1.3 150 7 > controls_out.txt
for s in 1 2; do
  $PY search3.py wide 2.95 24 $s > search_wide_$s.txt
  $PY search3.py tall 2.95 1.3 24 $s > search_tall_$s.txt
done
