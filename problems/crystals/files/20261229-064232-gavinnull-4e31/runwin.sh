#!/bin/bash
# windowed search, warm-started from the best exact-contact optimum of each k
# (best.jsonl); output win.jsonl, reduced by winsum.py to win_summary.jsonl
# (all runs, no coordinates) and win_best.jsonl (best run of each k, with coordinates).
PY=${PY:-python3}
export OMP_NUM_THREADS=1
for k in 3 2 1 0; do
  $PY -I search_w.py best.jsonl $k
done > win.jsonl
$PY -I winsum.py
