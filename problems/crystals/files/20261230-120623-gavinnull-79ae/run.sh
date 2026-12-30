#!/bin/sh
# Full cover: 16 processes, initial bisection depth 14, maximal depth 70, threshold T (default 17.222).
# Usage: sh run.sh OUTDIR [T]
gcc -O2 -std=c99 -Wall -ffp-contract=off -fno-fast-math -o smallgap smallgap.c -lm || exit 1
OUT=${1:-run}
T=${2:-17.222}
mkdir -p "$OUT"
for r in $(seq 0 15); do
  timeout 3000 ./smallgap cover 16 $r 14 70 $T > "$OUT/out_$r.txt" 2>&1 &
done
wait
grep -h RANK "$OUT"/out_*.txt | sort -k2 -V > "$OUT/summary.txt"
awk '{b+=$6; e+=$8; em+=$10; ns+=$12; f+=$14; c+=$20; t+=$22; if ($16>mx) mx=$16; if ($18>md) md=$18}
     END {printf "TOTAL ranks %d boxes %d excluded %d empty %d noshift %d fail %d max_excluded_total %.9f maxdepth %d cells %d cpu_sum %.1f s\n", NR, b, e, em, ns, f, mx, md, c, t}' "$OUT/summary.txt" >> "$OUT/summary.txt"
grep -h FAIL "$OUT"/out_*.txt | head -20 > "$OUT/fails_head.txt"
cat "$OUT/summary.txt"
echo "FAIL lines: $(cat "$OUT"/out_*.txt | grep -c FAIL)"
