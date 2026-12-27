"""Locate the smallest F near the scan's minimum and evaluate the
'unshrunk' control F_s = 1 + s (F - 1), s = 40000/39997 (shell, ramps and ball all scaled by s)."""
import sys
sys.argv = ["dual_check.py", "p1.json"]
import dual_check as dc
from flint import arb

best = None
for i in range(-2000, 2001):
    k = 45.149141 + i * 2e-6
    F, _ = dc.F_closed(arb(k))
    if best is None or F.mid() < best[1].mid():
        best = (k, F)
k, F = best
s = arb(40000) / 39997
print("near k=45.149: min over grid at k=%.6f, F = %s" % (k, F.str(10, radius=True)))
print("unshrunk control F_s = %s  (negative => control rejected)" % (1 + s * (F - 1)).str(10, radius=True))
