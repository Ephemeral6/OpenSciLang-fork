#!/bin/sh
# Reruns every check; needs numpy and scipy. Writes results.txt (about 15 min with 16 cores).
PY=${PY:-python3}
{
  echo '### love.py (reference Love numbers)'; $PY love.py
  $PY kern.py > /dev/null
  echo '### anal.py (integrals, weights, compensation, two-layer example)'; $PY anal.py
  $PY kern_fine.py > /dev/null
  echo '### lp3.py (first-order L_inf compensation on exact 1-km FD kernels)'; $PY lp3.py | grep -E 'check|^H=|^  H=|full check'
  echo '### twins.py (own twin pairs)'; $PY twins.py | grep -E 'RESULT|ref|plus|minus|diff'
  echo '### mode.py rec (record twin profiles in this solver)'; $PY mode.py rec
  echo '### fc.py (record finite-change profile, H=1000)'; $PY fc.py | tail -n 1
} > results.txt 2>&1
for H in 391 667 1050; do
  $PY mode.py $H 11 2355 2364 50 > m_${H}_11.out 2>&1 &
  $PY mode.py $H 26 5633 5653 300 > m_${H}_26.out 2>&1 &
done
$PY mode.py 1050 26 5633 5653 150 > m_1050_26_r150.out 2>&1 &
wait
echo '### mode.py (degree 11 and 26 eigenfrequencies, uHz; last arg = start radius km)' >> results.txt
for f in m_*.out; do echo "# $f"; cat "$f"; done >> results.txt
