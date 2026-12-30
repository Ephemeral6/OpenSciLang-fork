#!/bin/bash
# Commands actually used for this record (remote Linux server; Python 3.12, NumPy 2.5.5, SciPy 1.18.1, python-flint 0.9.0).
# All scripts of this record were copied into one working directory together with cert-R20.json of record 13c8.
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 OPENBLAS_CORETYPE=HASWELL
export MALLOC_MMAP_MAX_=0 MALLOC_TRIM_THRESHOLD_=200000000000 MALLOC_TOP_PAD_=1000000000   # speed only (as in 4ef6)

# 1. LPs (numerical search)
python lp3.py 20 0.02 t20_none.json --rows 45:0.002,200:0.008,1000:0.04 --refine 3                                   # no tails
python lp3.py 20 0.02 t20_tail.json --rows 45:0.002,200:0.008,1000:0.04 --refine 3 --tails 7:40:0.05 --eps 0.03     # main run
python lp3.py 28 0.02 t28_tail.json --rows 45:0.002,200:0.008,1200:0.04 --refine 3 --tails 7:40:0.05 --eps 0.03     # stopped during round 1
python lp3.py 20 0.02 t20_w.json --rows 7:0.002,26:0.0005,45:0.002,200:0.008,1000:0.04 --refine 5 \
  --tails 8.0:8.8:0.025,13.4:14.1:0.025,16.2:16.8:0.025,20.0:20.9:0.025,21.6:22.2:0.025,24.2:24.8:0.025,26.8:27.6:0.025,29.3:29.9:0.025,32.1:33.1:0.025,35.0:35.6:0.025 \
  --eps 0.02,0.05 --posrows 150:0.01 --pmin 0.05                                                                       # not certified

# 2. rounding and lam (numerical)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python make_cert3.py t20_tail.json cert-T20.json 1e-7 > mk_T20.txt

# 3. proof
python verify3.py cert-T20.json --procs 8 > ver_T20.txt          # about 26 minutes with 8 processes
python verify3.py cert-R20.json --procs 8 > ctl_R20.txt          # positive control: certificate of record 13c8 (no tails)

# 4. controls
python negctl3.py verify3.py cert-T20.json 1 4.446259 5.36708 > negctl_T20.txt
python negctl3.py verify3.py cert-T20.json 1000001/1000000 4.446259 >> negctl_T20.txt
python negctl3.py verify3.py cert-T20.json 1 0.001 8.404 --notails >> negctl_T20.txt
python control3.py cert-T20.json 12; python control3.py cert-T20.json 25; python control3.py cert-R20.json 12
python diag.py ../20261230-031416-gavinnull-4ef6/cert-R60.json > diag_output.txt   # run on the local machine
