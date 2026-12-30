# Commands actually used (remote Linux server, Python 3.12, numpy 2.5.5, scipy 1.18.1,
# sympy 1.14.0, mpmath 1.3.0, python-flint 0.9.0).  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=python3
# 1. candidate search (floating point, not part of the proof); args: N s0 beta kmin kmax out epsA epsB rounds
$P sep_lp2.py 3 0.72  4 2 24 v3_1e-6.json            1e-6 1e-4 6
$P sep_lp2.py 2 0.76  4 2 30 sc_2_0.76_4_30.json     1e-6 1e-4 6
$P sep_lp2.py 3 0.735 4 2 30 sc_3_0.735_4_30.json    1e-6 1e-4 6
$P sep_lp2.py 4 0.72  4 2 40 sc_4_0.72_4_40.json     1e-6 1e-4 6
$P sep_lp2.py 5 0.70  4 2 30 sc_5_0.70_4_30.json     1e-6 1e-4 6
# (scan: the same command for the (N, s0, beta, kmax) listed in scan_summary.txt)
# 2. rounding to dyadic rationals (denominator 2^80) + exact check; writes cert_N*_s*.json
$P cert_sep.py v3_1e-6.json 3 18/25 80
$P cert_sep.py sc_2_0.76_4_30.json 2 19/25 80
$P cert_sep.py sc_3_0.735_4_30.json 3 147/200 80
$P cert_sep.py sc_4_0.72_4_40.json 4 18/25 80
$P cert_sep.py sc_5_0.70_4_30.json 5 7/10 80
# 3. re-check stored certificates with both checkers
for f in cert_N*.json; do $P cert_sep.py $f; $P check2.py $f; done      # -> cert_out.txt
# 4. controls
sh controls.sh          # -> controls_out.txt, control_ft_out.txt
$P obstruction.py       # -> obstruction_out.txt
