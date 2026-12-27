#!/bin/sh
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
( timeout 3000 ${PYTHON:-python} gmass.py . 12 --chain 4; timeout 3000 ${PYTHON:-python} gmass.py . 24 --chain 4,12 ) > gmass_out.txt 2>&1