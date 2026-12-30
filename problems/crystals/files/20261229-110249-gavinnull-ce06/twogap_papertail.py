# The same Arb computation as twogap_cert.py, but with the tail rules stated
# in PROOF.md ("Two-gap comparison", last paragraph) instead of explicit sums:
#   shells l>=3 : the l=3 summand times 103/100  (needs ratio < 1/40)
#   n>=3 sums   : the n=3 (odd) and n=4 (even) costs times 201/200 (needs ratio < 1/210)
# It also checks the two ratio claims (4/3)^10 e^{-2 pi r Z} < 1/40 and
# 4 e^{-2 pi r Z} < 1/210 on every slab.
# usage: python3 twogap_papertail.py      (paper values, 6 slabs, 256 cells)
import sys
sys.argv = sys.argv[:1]
import twogap_cert as tc
from flint import arb


def paper_shell_sum(fn, r, z, lmin, pw):
    tot = arb(0)
    for l in range(lmin, 3):
        tot += fn(l)
    return tot + fn(3) * arb(103) / 100


tc.shell_sum = paper_shell_sum
ok = True
for j in range(tc.NSLAB):
    d = tc.slab(j)
    e = (-2 * tc.PI * d["r"] * tc.Z).exp()
    q1 = (arb(4) / 3) ** 10 * e < arb(1) / 40
    q2 = 4 * e < arb(1) / 210
    cS = d["T"] - arb(201) / 200 * (d["even4"] + d["oddS3"])
    cD = d["vert2"] - arb(201) / 200 * d["oddD3"]
    good = q1 and q2 and cS > arb("0.04") and cD > arb("0.69")
    ok = ok and good
    print("slab %d: ratio<1/40 %s ratio<1/210 %s  cS in %s  cD in %s  pass %s"
          % (j, q1, q2, tc.show(cS, 10), tc.show(cD, 10), good))
print("PAPER TAIL RULES, ALL SLABS PASS (cS>4/100, cD>69/100):", ok)
