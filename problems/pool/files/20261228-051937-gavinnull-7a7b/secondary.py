"""Secondary checks, written independently: relative-error closed form,
pair counts, integer division round trip, and split rounding grid."""
from fractions import Fraction as F
import math
import numpy as np

H = F(1, 2)
rnd = lambda x: math.floor(x + H)

# relative-error supremum on cell (i, r), i, r >= 1: compare the corners
def rel_corners(i, r):
    lo = (i - H) * (r - H)   # attained (closed lower ends)
    hi = (i + H) * (r + H)   # not attained
    return max((i * r - lo) / lo, (hi - i * r) / hi)

mism = sum(rel_corners(i, r) != F(4 * i * r, (2 * i - 1) * (2 * r - 1)) - 1
           for i in range(1, 60) for r in range(1, 600))
print("closed form 4ir/((2i-1)(2r-1)) - 1 mismatches (i<60, r<600):", mism)
print("rel sup r=65535, i=1,2,10,50,255:",
      [round(float(rel_corners(i, 65535)), 6) for i in (1, 2, 10, 50, 255)])

# count pairs with worst relative error <= p, exact integer inequality
# 4ir*den <= (den+num)(2i-1)(2r-1)
def count(rmax, num, den):
    i = np.arange(1, 256, dtype=np.int64)[:, None]
    r = np.arange(1, rmax + 1, dtype=np.int64)[None, :]
    ok = 4 * i * r * den <= (den + num) * (2 * i - 1) * (2 * r - 1)
    return int(ok.sum())
N = 255 * 65535
for num, den in ((1, 100), (5, 100), (10, 100)):
    c = count(65535, num, den)
    print(f"pairs rel<={num}/{den}:", c, "of", N, f"{c / N:.4f}")
print("r<=510 pairs rel<=1%:", count(510, 1, 100), "of", 255 * 510)

# integer division round trip A -> S = A // L -> S * L
pairs = [(A, L) for A in range(256) for L in range(1, 256)]
ex = sum((A // L) * L == A for A, L in pairs)
loss = max(A - (A // L) * L for A, L in pairs)
argl = [p for p in pairs if p[0] - (p[0] // p[1]) * p[1] == loss]
print("floor-div pairs", len(pairs), "exact", ex, "max loss", loss, "at", argl)
rd = lambda A, L: rnd(F(A, L))
exr = sum(rd(A, L) * L == A for A, L in pairs)
lr = max(abs(A - rd(A, L) * L) for A, L in pairs)
print("round-div exact", exr, "max |dev|", lr,
      "at", [p for p in pairs if abs(p[0] - rd(*p) * p[1]) == lr][:5])

# split rounding: round(R1)+round(R2) vs round(R1+R2), grid step 0.05 on [0,10]
g = [F(k, 20) for k in range(201)]
d = [abs(rnd(a) + rnd(b) - rnd(a + b)) for a in g for b in g]
print("split grid", len(d), "differ", sum(x != 0 for x in d), "max", max(d))
print("R1=R2=1.4, I=10:", 10 * (rnd(F(14, 10)) * 2), 10 * rnd(F(28, 10)), 10 * F(28, 10))
print("Ex 9.8 heated: I_mA =", float(F(9000, 2940)), "-> round", rnd(F(9000, 2940)),
      "mV", rnd(F(9000, 2940)) * 2940)
print("u16*u16 =", 65535 ** 2, "<= 2^32-1:", 65535 ** 2 <= 2 ** 32 - 1)
