"""Continuous lower bound for Eq. (7) of kelvin-contact-bound/transport.md:
2k^2(1-w) + 2k s d + w d^2 >= b on [k/2, 1], s = sqrt(1-w^2),
d = sqrt(1-(k-w)^2) - s.  s decreases in w; d increases in w (d' =
(k-w)/sqrt(1-(k-w)^2) + w/s > 0, for w > k because x/sqrt(1-x^2) increases
and w - k < w); d >= 0 for w >= k/2.  So on [l, R] the left side is
>= 2k^2(1-R) + 2k s(R) d(l) + l d(l)^2.  Exact rationals, square roots
rounded outward at step 2^-60.
usage: python eq7_check.py N"""
import sys
from fractions import Fraction as F
from math import isqrt

S = 1 << 60
k, b = F(9, 10), F(874, 1000)

def sqlo(x):
    return F(isqrt(x.numerator * S * S // x.denominator), S)

def sqhi(x):
    return sqlo(x) + F(1, S)

N = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
best = None
for i in range(N):
    l = k / 2 + (1 - k / 2) * i / N
    R = k / 2 + (1 - k / 2) * (i + 1) / N
    sR = sqlo(1 - R * R)
    dl = max(F(0), sqlo(1 - (k - l) ** 2) - sqhi(1 - l * l))
    lb = 2 * k * k * (1 - R) + 2 * k * sR * dl + l * dl * dl
    if best is None or lb < best[0]:
        best = (lb, l, R)
print("N =", N, "min lower bound", float(best[0]), "on [%.6f, %.6f]" % (float(best[1]), float(best[2])))
print("Eq. (7) with b = 0.874 certified:", best[0] >= b)
