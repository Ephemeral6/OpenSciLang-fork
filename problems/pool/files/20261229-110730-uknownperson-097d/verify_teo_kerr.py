#!/usr/bin/env python3
"""Independent verification for Teo vs Kerr weak-deflection truncation
(Jusufi & Ovgun, Phys. Rev. D 97, 024042, 2018; arXiv:1708.06725v2).

Requires numpy. Run: python verify_teo_kerr.py
"""
from fractions import Fraction as F
import math
import numpy as np

XG, WG = np.polynomial.legendre.leggauss(600)


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def gl(fn, lo, hi):
    x = 0.5 * (hi - lo) * XG + 0.5 * (hi + lo)
    return 0.5 * (hi - lo) * float(np.sum(WG * fn(x)))


def teo_alpha(b0, a, b, s):
    L = s * b
    lo, hi = 0.0, 2.0 / abs(L)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if (1.0 - 2.0 * a * L * mid ** 3) - abs(L) * mid > 0.0:
            lo = mid
        else:
            hi = mid
    u0 = 0.5 * (lo + hi)

    def f(v):
        u = u0 * (1.0 - v * v)
        w = 2.0 * a * u ** 3
        num = 2.0 * a * u * (1.0 - w * L) + L
        den = np.sqrt((1.0 - b0 * u) * ((1.0 - w * L) ** 2 - (L * u) ** 2))
        return num / den * 2.0 * u0 * v

    return s * 2.0 * gl(f, 0.0, 1.0) - math.pi


def schw_alpha(m, b):
    lo, hi = 0.0, 2.0 / b
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if (1.0 / (b * b)) - mid * mid * (1.0 - 2.0 * m * mid) > 0.0:
            lo = mid
        else:
            hi = mid
    u0 = 0.5 * (lo + hi)

    def f(v):
        u = u0 * (1.0 - v * v)
        return 1.0 / np.sqrt((1.0 / (b * b)) - u * u * (1.0 - 2.0 * m * u)) * 2.0 * u0 * v

    return 2.0 * gl(f, 0.0, 1.0) - math.pi


def contract(b0, a, b, *, units):
    if units != ("km", "km^2", "km"):
        return "reject: unit mismatch"
    if not all(type(v) is int for v in (b0, a, b)):
        return "reject: non-integer input"
    if not (1 <= b0 < 2 ** 16 and 1 <= b < 2 ** 16 and 0 <= a < 2 ** 32):
        return "reject: out of representation range"
    if not (100 * b0 <= b and 100 * a <= b * b):
        return "reject: outside weak-field precondition"
    return (b0 * b, 4 * a, b * b)


def main():
    # Exact algebraic degeneracy & static 2nd-order difference
    m, aK = F(1, 1), F(1, 2)
    b0, aT = 4 * m, m * aK
    for b in (F(100), F(1000), F(37)):
        for sgn in (+1, -1):
            check(b0 / b + sgn * 4 * aT / (b * b) == 4 * m / b + sgn * 4 * aK * m / (b * b), "degeneracy")
    for mb in (F(1, 100), F(1, 1000)):
        check(F(15, 4) * mb ** 2 - F(3, 16) * (4 * mb) ** 2 == F(3, 4) * mb ** 2, "static 2nd-order diff")
    check(2 * F(3, 8) * F(1, 4) == F(3, 16), "analytical 3pi/16")

    # Tests A-D & worked example
    for z in (0.01, 0.1, 0.3, 0.5):
        direct = math.pi - gl(lambda p: np.sqrt(1.0 - z * np.sin(p)), 0.0, math.pi)
        closed = math.pi - 4.0 * math.sqrt(1.0 - z) * gl(
            lambda t: np.sqrt(1.0 - (2.0 * z / (z - 1.0)) * np.sin(t) ** 2), 0.0, math.pi / 4.0
        )
        check(abs(direct - closed) < 1e-13, f"Eq. 36 z={z}")

    t_b = (teo_alpha(1.25e-3, 0.0, 1.0, +1) - 1.25e-3) / (1.25e-3 ** 2)
    s_c = (schw_alpha(6.25e-4, 1.0) - 4 * 6.25e-4) / (6.25e-4 ** 2)
    check(abs(t_b - 3 * math.pi / 16) < 1e-3, "Teo 3pi/16")
    check(abs(s_c - 15 * math.pi / 4) < 0.05, "Schw 15pi/4")
    ap = teo_alpha(0.0, 2.5e-4, 1.0, +1)
    ar = teo_alpha(0.0, 2.5e-4, 1.0, -1)
    check(abs((ar - ap) / (2 * 2.5e-4) - 4.0) < 1e-4, "Teo spin coeff 4")

    # Worked example & strong field
    ex_t = teo_alpha(0.008, 0.0, 1.0, +1)
    ex_s = schw_alpha(0.002, 1.0)
    ex_y05 = teo_alpha(0.5, 0.0, 1.0, +1)
    check(abs((ex_s - ex_t) - 9.554227e-6) < 1e-9, "worked example diff")
    check(abs(ex_y05 - 0.733837960) < 1e-6, "strong field y=0.5")

    # Pure-integer contract & rejections
    u = ("km", "km^2", "km")
    check(contract(8, 2, 1000, units=u) == (8000, 8, 1000000), "positive example")
    check(contract(1, 100, 100, units=u) == (100, 400, 10000), "boundary example")
    for args in [(0, 2, 1000), (8, 2, 16), (8, 10 ** 6, 1000), (8, 1.0, 1000), (8, True, 1000), (8, 2, 65536)]:
        check(contract(*args, units=u).startswith("reject:"), f"reject {args}")
    check(contract(8, 1, 1000, units=("km", "km", "km")) == "reject: unit mismatch", "unit reject")
    print(f"OK: Teo 2nd={t_b:.10f}, Schw 2nd={s_c:.10f}, diff={ex_s-ex_t:.6e}, y=0.5={ex_y05:.9f}")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
