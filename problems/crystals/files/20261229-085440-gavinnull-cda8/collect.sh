#!/bin/bash
# collect check_caps.txt and logs.txt (run in the work directory)
PY=${PY:-python3}
: > check_caps.txt
for d in 0.738863 0.85 0.97; do
  echo "== python check_caps.py out/hc3_d$d.json cfg/caps3_d$d.json" >> check_caps.txt
  $PY check_caps.py out/hc3_d$d.json cfg/caps3_d$d.json >> check_caps.txt
done
: > logs.txt
for f in log/*.log; do
  echo "== $f" >> logs.txt
  grep -E "^it|status|^E =" "$f" >> logs.txt
done
