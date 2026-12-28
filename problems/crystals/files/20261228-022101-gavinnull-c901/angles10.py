"""Exact check of the ten directions in ten.json (independent of check_ten.py / ten.py).

For integer vectors u, v: cos(theta) = d / sqrt(n_u n_v), d = u.v.
An angle window condition cos(theta) <= c (theta >= alpha) or cos(theta) >= c
(theta <= alpha) is decided with rationals: cos(alpha) is enclosed in a rational
interval [lo, hi] of width < 1e-40 (mpmath, 60 digits), and d/sqrt(N) is compared
against lo/hi via sign-aware squaring. A comparison is 'undecided' if the
enclosure of cos(alpha) does not separate it.
Usage: python angles10.py ten.json
"""
import json, sys
from fractions import Fraction as F
from itertools import combinations
import mpmath as mp

mp.mp.dps = 60


def cos_enclosure(deg):
    c = mp.cos(mp.pi * mp.mpf(deg.numerator) / deg.denominator / 180)  # deg: Fraction
    eps = mp.mpf(10) ** -45
    return F(str(mp.nstr(c - eps, 55))), F(str(mp.nstr(c + eps, 55)))


def cmp_cos(d, N, q):
    """sign of d/sqrt(N) - q for rational q, exact."""
    # d/sqrt(N) vs q
    if d >= 0 and q <= 0:
        return 1 if (d > 0 or q < 0) else 0
    if d <= 0 and q >= 0:
        return -1 if (d < 0 or q > 0) else 0
    lhs, rhs = F(d * d, N), q * q
    s = (lhs > rhs) - (lhs < rhs)
    return s if d > 0 else -s


def le(d, N, encl):  # cos <= cos(alpha)  i.e. theta >= alpha ; returns True/False/None
    lo, hi = encl
    if cmp_cos(d, N, lo) <= 0:
        return True
    if cmp_cos(d, N, hi) > 0:
        return False
    return None


def ge(d, N, encl):  # cos >= cos(alpha)  i.e. theta <= alpha
    lo, hi = encl
    if cmp_cos(d, N, hi) >= 0:
        return True
    if cmp_cos(d, N, lo) < 0:
        return False
    return None


def check(vs, near_lo, near_hi, far_lo):
    E = {a: cos_enclosure(a) for a in (near_lo, near_hi, far_lo)}
    ok = bad = und = 0
    for u, v in combinations(vs, 2):
        d = sum(a * b for a, b in zip(u, v))
        N = sum(a * a for a in u) * sum(b * b for b in v)
        # theta >= near_lo  <=> cos <= cos(near_lo); theta <= near_hi <=> cos >= cos(near_hi)
        n1, n2 = le(d, N, E[near_lo]), ge(d, N, E[near_hi])
        f = le(d, N, E[far_lo])
        isnear = True if (n1 and n2) else (False if (n1 is False or n2 is False) else None)
        res = True if (isnear or f) else (False if (isnear is False and f is False) else None)
        if res is True:
            ok += 1
        elif res is False:
            bad += 1
        else:
            und += 1
    return ok, bad, und


vs = json.load(open(sys.argv[1]))
print("vectors", len(vs), "all integer:", all(isinstance(x, int) for v in vs for x in v))
# distinct directions: no pair parallel (cross product zero with positive dot)
par = 0
for u, v in combinations(vs, 2):
    cr = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
    if cr == (0, 0, 0):
        par += 1
print("parallel/antiparallel pairs:", par)
angs = []
for u, v in combinations(vs, 2):
    d = sum(a * b for a, b in zip(u, v))
    N = sum(a * a for a in u) * sum(b * b for b in v)
    angs.append(float(mp.degrees(mp.acos(d / mp.sqrt(N)))))
print("float angles: %d in [57,63], %d >= 96, other %d, min %.4f max %.4f" % (
    sum(57 <= a <= 63 for a in angs), sum(a >= 96 for a in angs),
    sum(not (57 <= a <= 63 or a >= 96) for a in angs), min(angs), max(angs)))
print("near angles sorted:", " ".join("%.4f" % a for a in sorted(a for a in angs if a < 90)))
print("far angles min: %.4f" % min(a for a in angs if a > 90))
for s in ("0", "0.3", "0.4", "0.45", "0.5", "0.6"):
    t = F(s)
    lo, hi, fl = 57 + t, 63 - t, 96 + t
    ok, bad, und = check(vs, lo, hi, fl)
    print("narrow %s deg: window [%s,%s] U [%s,180]: pass %d fail %d undecided %d" % (
        s, float(lo), float(hi), float(fl), ok, bad, und))
