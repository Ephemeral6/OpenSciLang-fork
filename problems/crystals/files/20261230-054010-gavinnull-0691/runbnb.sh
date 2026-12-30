#!/bin/bash
# usage: bash runbnb.sh NPROC RSTAR MINLOG2 [NCHUNKS]
# The MALLOC_* settings stop glibc from returning large numpy buffers to the
# kernel after every batch (otherwise page faults dominate); they only affect speed.
export OPENBLAS_NUM_THREADS=1
export MALLOC_MMAP_THRESHOLD_=4294967296 MALLOC_TRIM_THRESHOLD_=17179869184 MALLOC_TOP_PAD_=1073741824
cd "$(dirname "$0")"
exec "${PYTHON:-python3}" bnb.py "$@"
