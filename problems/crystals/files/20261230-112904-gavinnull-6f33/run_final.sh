#!/bin/bash
cd "$(dirname "$0")"
PY=${PY:-python3}
( timeout 1200 $PY n3cert.py 0.855 1.032 0.62 0.90 6 32 128 6 30 0.006 0.02 0.02 > n3cert_out.txt 2>&1 ) &
( OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 timeout 3000 $PY n3controls.py 300 1 0.0250 0.3698 8 > n3controls_out.txt 2>&1 ) &
wait
sha256sum n3cert.py n3controls.py convex_lemma.py
