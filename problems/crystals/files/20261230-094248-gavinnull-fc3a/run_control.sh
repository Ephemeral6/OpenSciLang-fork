#!/bin/sh
# float control of the full inequality in each window (not part of the proof)
P=${PY:-python3}
{
$P control.py 0.96 0.99 0.76 0.83 3.458 43.97 4.046e-4 200 1
$P control.py 0.94 1.00 0.64 0.83 2.395 9.140 1.383e-4 200 2
$P control.py 0.94 1.00 0.68 0.85 1.923 6.268 1.663e-4 200 3
$P control.py 0.94 1.00 0.74 0.87 1.508 5.787 1.509e-4 200 4
$P control.py 0.94 1.00 0.76 0.88 1.281 3.292 1.304e-4 200 5
$P control.py 0.86 1.02 0.72 0.84 2.309 11.558 7.219e-5 200 6
$P control.py 0.94 1.08 0.74 0.83 2.001 8.213 2.923e-4 200 7
} > control_out.txt 2>&1