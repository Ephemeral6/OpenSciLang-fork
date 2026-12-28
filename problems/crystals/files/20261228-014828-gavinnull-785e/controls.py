"""Negative controls: rigorous F values at the near-touching frequencies (uses lpcheck.F_direct).
usage (from the directory containing lpcheck.py and the cert files): python -I controls.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from flint import ctx
import lpcheck as L
ctx.prec = 160


def localmin(c, lo, hi, it=80):
    a, b = Fr(lo), Fr(hi)
    for _ in range(it):
        m1, m2 = a + (b - a) / 3, b - (b - a) / 3
        f1 = L.F_direct(c, L.A_(m1)).mid()
        f2 = L.F_direct(c, L.A_(m2)).mid()
        if f1 < f2:
            b = m2
        else:
            a = m1
    k = Fr(float((a + b) / 2)).limit_denominator(10 ** 12)
    return k, L.F_direct(c, L.A_(k))


for name, lo, hi in [('cert-R14.json', 20.91, 20.92), ('cert-R20.json', 41.17, 41.19),
                     ('cert-R24.json', 21.39, 21.40), ('cert-R28.json', 4.50, 4.52),
                     ('cert-R36.json', 20.07, 20.09)]:
    c = L.load(name)
    k, F = localmin(c, lo, hi)
    print(f"{name}: local min of F near k = {float(k):.9f}: F = {F}")
for s in (Fr(1) + Fr(1, 10 ** 6), Fr(1) + Fr(3001, 10 ** 11)):
    c = L.load('cert-R36.json', s)
    k, F = localmin(c, 20.07, 20.09)
    print(f"cert-R36.json with lam*{s}: F({float(k):.9f}) = {F}  strictly negative: {F.upper() < 0}")
