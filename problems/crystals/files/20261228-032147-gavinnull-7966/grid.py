"""Floating-point (mpmath, 30 digits) grid scan: min of p and of the relative margin of (B).
Reference only; the exact proof is bern_check.py.  Usage: python grid.py CERT.json"""
import json, sys
import mpmath as mp
from math import factorial

mp.mp.dps = 30
d = json.load(open(sys.argv[1]))
a = [mp.mpf(int(x.split("/")[0])) / int(x.split("/")[1]) for x in d["p"]]
num, den = d["s"].split("/")
s = mp.mpf(int(num)) / int(den)
p = lambda k: sum(c * k ** i for i, c in enumerate(a))
best = min((p(mp.mpf(i) / 100), i / 100) for i in range(0, 8001))
print("min p on k=0..80 step 0.01: %s at k=%s" % (mp.nstr(best[0], 10), best[1]))


def H4(r):
    z = mp.mpc(1, r)
    return sum(c * factorial(n + 3) * (z ** (n + 4)).imag / (r * (1 + r * r) ** (n + 4))
               for n, c in enumerate(a))


V = lambda x: x ** -12 - 2 * x ** -6
best = min(((V(s * r) - H4(r)) / abs(V(s * r)), float(r))
           for r in (mp.mpf(i) / 400 for i in range(1, 4001)))
print("min relative margin of (B) on r=0.0025..10 step 0.0025: %s at r=%s" % (mp.nstr(best[0], 6), best[1]))
