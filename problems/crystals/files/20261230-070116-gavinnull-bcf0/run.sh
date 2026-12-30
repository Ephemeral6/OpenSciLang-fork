#!/bin/sh
# Rerun of the window-complement certificate (record 20261230-070116-gavinnull-bcf0).
# Copy lp_cert.py and lp_cert2.py from ../20261229-102050-gavinnull-587b/ (unchanged) into
# this directory first.  usage: sh run.sh PYTHON NPROC
PY=${1:-python3}; NP=${2:-16}
export NL=256 NCH=2048 TLIMIT=100000
$PY win_cert.py 0.625 -8.611063548223 $NP run_win.json > log_win.txt
$PY ctl_win.py 60 2 > ctl_out.txt          # float controls, not part of the proof
