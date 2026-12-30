#!/bin/sh
# Commands that produced the outputs reported in record 20261230-094248-gavinnull-fc3a.
# Run in this directory; needs python-flint 0.9.0 (vertw.py, latw.py) and NumPy/SciPy (scan*.py, control.py).
# Set OMP_NUM_THREADS=1.  Window ends are given in hundredths: ALO AHI HLO HHI.
P=${PY:-python3}

# floating-point scans (numerical only)
$P scan.py  > scan_out.txt
$P scan2.py > scan2_out.txt
$P scan3.py > scan3_out.txt

# vertical / distant-layer constants (one process each, a few minutes)
for w in "96 99 76 83" "94 100 64 83" "94 100 68 85" "94 100 74 87" "94 100 76 88" "86 102 72 84" "94 108 74 83"; do
  $P vertw.py all $w > vert_$(echo $w | tr ' ' _).txt
done

# lateral growth certificates: latw.py KAPPA NPROC NZ NA ALO AHI HLO HHI
$P latw.py 3.30 11 96 12 94 100 64 83 > lat_94_100_64_83_k3.30.txt
$P latw.py 2.35 11 96 12 94 100 68 85 > lat_94_100_68_85_k2.35.txt
$P latw.py 1.65 11 96 12 94 100 74 87 > lat_94_100_74_87_k1.65.txt
$P latw.py 1.38 11 96 12 94 100 76 88 > lat_94_100_76_88_k1.38.txt
$P latw.py 2.55 6 48 12 86 94 72 84   > lat_86_94_72_84_k2.55.txt    # window E, lower a-half
$P latw.py 2.55 6 48 12 94 102 72 84  > lat_94_102_72_84_k2.55.txt   # window E, upper a-half
$P latw.py 2.22 10 96 12 94 108 74 83 > lat_94_108_74_83_k2.22.txt

# negative control: kappa above the numerical minimum 1.492 near h = 0.88, expected to FAIL
$P latw.py 1.55 10 24 12 94 100 86 88 > neg_lat_94_100_86_88_k1.55.txt 2>&1

# floating-point control of the full inequality
sh run_control.sh
