#!/bin/bash
# exact (cert.py) and interval (cert2.py) certification of the best witness of every k,
# plus a negative control (k = 3 with a bound above the floating-point optimum).
# Run in the directory that holds best.jsonl; output was saved as cert_out.txt.
PY=${PY:-python3}
D=1000000000000
for kl in "0 0.92744" "1 0.94216" "2 0.96587" "3 0.97966" "4 1.0012" "5 1.0180"; do
  set -- $kl
  $PY -I cert.py best.jsonl $1 $D $2 w$1.json
  $PY -I cert2.py w$1.json
  echo
done
echo "negative control: k=3 with LB = 0.9796621"
$PY -I cert.py best.jsonl 3 $D 0.9796621 wneg.json | tail -1
$PY -I cert2.py wneg.json
rm -f wneg.json
