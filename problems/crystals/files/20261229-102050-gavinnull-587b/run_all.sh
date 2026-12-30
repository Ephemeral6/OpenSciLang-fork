#!/bin/sh
# Rerun of both certificates (one command each, no per-chunk time limit, one root per chunk).
# usage: sh run_all.sh PYTHON NPROC
PY=${1:-python3}; NP=${2:-16}
export NL=256 NCH=2048 TLIMIT=100000
$PY lp_cert2.py on 0 0.625 -8.2 $NP run_on82.json > log_on82.txt
$PY lp_cert2.py out 0.1 0.625 -8.611063548223 $NP run_out10.json > log_out10.txt
