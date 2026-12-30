#!/bin/bash
# Commands actually used for this record (remote Linux server, Python 3.12, NumPy 2.5.5, SciPy 1.18.1, python-flint 0.9.0).
# lp2.py, check513.py, negctl.py: this record.  make_cert.py, verify.py: record 20261227-031208-gavinnull-13c8.
# verify513.py: record lj-r36-fft-check.  All were copied into one working directory.
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 OPENBLAS_CORETYPE=HASWELL
# page faults on fresh memory were very slow on the shared server; keep freed memory in the heap (speed only)
export MALLOC_MMAP_MAX_=0 MALLOC_TRIM_THRESHOLD_=200000000000 MALLOC_TOP_PAD_=1000000000

# 1. LPs (numerical search; the R = 48 run was stopped after round 2, R = 60 after round 2, R = 72 after round 1)
python lp2.py 48 0.02 lp48.json --rows 45:0.001,200:0.008,1500:0.04 --refine 8
python lp2.py 60 0.02 lp60.json --rows 45:0.001,200:0.008,1800:0.04 --refine 8
python lp2.py 72 0.02 lp72.json --rows 45:0.001,200:0.008,2000:0.04 --refine 4 --pw 0.0015 --pd 0.00005

# 2. rounding and choice of lam (numerical)
for R in 48 60 72; do python make_cert.py lp$R.json cert-R$R.json 1e-7; done

# 3. proofs
for R in 48 60 72; do python -I -B check513.py verify513.py cert-R$R.json 0.00000005 > check513_R$R.txt; done
python verify.py cert-R48.json --procs 8 > arb_R48.txt
python verify.py cert-R60.json --procs 8 > arb_R60.txt

# 4. controls and trend
python -I -B check513.py verify513.py cert-R20.json 0.000000029999     # 13c8's certificate, positive control
python -I -B negctl.py verify513.py cert-R48.json 21.142451 > negctl_R48.txt
python fit.py
