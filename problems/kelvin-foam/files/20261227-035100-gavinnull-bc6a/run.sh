#!/bin/sh
# Runs on a Linux server; FLAT = kelvin-flat-tcp attachments, CURVED = kelvin-curved-tcp attachments
# (here both copied into the working directory). PY = a Python with numpy.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=${PY:-python3}
{ $PY --version; $PY -c "import numpy; print('numpy', numpy.__version__)"; lscpu | grep 'Model name'; } > env.txt 2>&1
/usr/bin/time -v $PY scaling.py kelvin_flat.json a15_flat.json c15_flat.json z_flat.json sigma_flat.json \
    c14_flat.json c36_flat.json n56_flat.json > out_structures.jsonl 2> time_structures.txt
$PY scaling.py --controls a15_flat.json > out_controls.jsonl 2> err_controls.txt
