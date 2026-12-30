#!/bin/bash
# main certificate (Bai's local box, 6 slabs) and reach scans; at most 8 processes
cd "$(dirname "$0")"
PY=${PY:-python3}
run() { out=$1; shift; ( /usr/bin/time -f "elapsed %e s" timeout 3000 $PY n3cert.py "$@" > $out 2>&1 ) & }
run main_out.txt      0.855 1.032 0.62 0.90 6  32 128 6 30 0.006 0.02 0.02
run reach_U095.txt    0.855 1.032 0.62 0.95 12 24 96  6 30 0.006 0.02 0.02
run reach_U100.txt    0.855 1.032 0.62 1.00 12 24 96  6 30 0.006 0.02 0.02
run reach_U110.txt    0.855 1.032 0.62 1.10 12 24 96  6 30 0.006 0.02 0.02
run reach_L061.txt    0.855 1.032 0.61 0.90 12 24 96  6 30 0.006 0.02 0.02
run reach_L060.txt    0.855 1.032 0.60 0.90 12 24 96  6 30 0.006 0.02 0.02
run reach_L058.txt    0.855 1.032 0.58 0.90 12 24 96  6 30 0.004 0.02 0.02
run reach_L060t.txt   0.855 1.032 0.60 0.90 12 24 96  6 30 0.003 0.02 0.02
wait
grep -H -E "PASS|elapsed" main_out.txt reach_*.txt
