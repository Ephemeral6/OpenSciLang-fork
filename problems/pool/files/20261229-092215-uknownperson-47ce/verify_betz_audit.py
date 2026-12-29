#!/usr/bin/env python3
"""Independent exact-rational verification of mathematical claims in legacy-d76ec0ac0cc9
(West & Lele 2020, Energies 13(5):1078; Wang & Yang 2023, Energies 16(24):8051).
Note: Does NOT execute or import any author code. Standard library only.
"""
from fractions import Fraction as F
import math


def betz(ctp):
    a = ctp / (4 + ctp)
    return a, 4 * a * (1 - a), 4 * a * (1 - a) ** 2


def main():
    print("=== 1. Eq. (10) momentum factor-of-2 & pressure gauge ===")
    for label, ctp in [("CT'=2", F(2)), ("CT'=1.33", F(133, 100))]:
        a, ct, cp = betz(ctp)
        ua, ub = F(1), 1 - 2 * a
        aa, ab = 1 - a, (1 - a) / (1 - 2 * a)
        if aa * ua != ab * ub:
            raise RuntimeError("mass conservation failed")
        mke_i = (F(1, 2) * (aa * ua**3 - ab * ub**3)) / F(1, 2)
        mke_ii_1 = (aa * ua * 1 - ab * ub * 1) / F(1, 2)
        mom_printed = (F(1, 2) * (aa * ua**2 - ab * ub**2)) / F(1, 2)
        mom_exact = (aa * ua**2 - ab * ub**2) / F(1, 2)
        pres_1 = (aa * 1 - ab * 1) / F(1, 2)
        print(f"{label}: a={a}, Betz CP={cp} ({float(cp):.6f}), Betz CT={ct} ({float(ct):.6f})")
        print(f"  Eq.(7): i={mke_i}, ii(P=1)={mke_ii_1}")
        print(f"  Eq.(10) printed i={mom_printed} vs exact i={mom_exact}, ratio={mom_printed/mom_exact}")
        print(f"  Eq.(10) printed ii(P=1)={pres_1} ({float(pres_1):.6f}), sum={mom_printed+pres_1} ({float(mom_printed+pres_1):.6f})")

    print("\n=== 2. Eq. (14) -> Eq. (15) missing factor of 2 ===")
    for label, ctp, gm, g2 in [
        ("half-wake CT'=2", F(2), F(1, 2), F(1, 2)),
        ("half-wake CT'=6", F(6), F(1, 2), F(1, 2)),
        ("3/4-wake  CT'=6", F(6), F(3, 4), F(3, 4)),
        ("uniform   CT'=2", F(2), F(0), F(0)),
    ]:
        a = ctp / (4 + ctp)
        var = g2 - gm**2
        eq14 = 4 * a**2 * var / (1 - 2 * a * gm)**2
        eq15_fixed = 4 * ctp**2 * var / (4 + ctp * (1 - 2 * gm))**2
        eq15_printed = 4 * ctp**2 * var / (4 + ctp * (1 - gm))**2
        if eq14 != eq15_fixed:
            raise RuntimeError("algebraic substitution mismatch")
        if eq14 > 0:
            rel = (eq15_printed - eq14) / eq14
            print(f"{label}: eq14={eq14} ({float(eq14):.6f}), printed={eq15_printed} ({float(eq15_printed):.6f}), err={float(rel)*100:.2f}%, exact/printed={float(eq14/eq15_printed):.4f}x")
        else:
            print(f"{label}: eq14={eq14}, printed={eq15_printed}")
    print(f"Pole <g>=3/4, CT'=8: true_denom={4+8*(1-2*F(3,4))}, printed_denom={4+8*(1-F(3,4))}")

    print("\n=== 3. Shape-factor bounds (alpha, beta) ===")
    a_lo, a_hi = F(984, 1000), F(1009, 1000)
    b_lo, b_hi = F(991, 1000), F(1003, 1000)
    r_min = a_lo**2 / b_hi
    r_max = a_hi**2 / b_lo
    print(f"Reported box min a^2/b = {r_min} ({float(r_min):.6f}, {(float(r_min)-1)*100:+.3f}%)")
    print(f"Reported box max a^2/b = {r_max} ({float(r_max):.6f}, {(float(r_max)-1)*100:+.3f}%)")
    print(f"Admissible subset [1, 1.009^2] = [1.000000, {float(a_hi**2):.6f}] (+0.000% to {(float(a_hi**2)-1)*100:+.3f}%)")

    print("\n=== 4. Geometry, comparison pair, and Rattle sketch arithmetic ===")
    sx, sy = math.pi / 0.4, math.pi / 0.6
    print(f"Table 1: Sx={sx:.4f}, Sy={sy:.4f}, Sx*Sy={sx*sy:.2f}")
    print(f"Wang&Yang a=1/4: CT'={4*F(1,4)/(1-F(1,4))}, CT={4*F(1,4)*(1-F(1,4))}, ratio_to_0.1974={float(F(3,4)/F(1974,10000)):.4f}x")
    print(f"Rattle u32: 1400^3={1400**3}, 1626^3={1626**3}, 16*1400^3={16*1400**3}")
    for c in range(1001):
        lhs = 16 * (400 + c)**3 - 27 * 640000 * c
        rhs = 16 * (c - 200)**2 * (c + 1600)
        if lhs != rhs or lhs < 0 or ((lhs == 0) != (c == 200)):
            raise RuntimeError(f"Betz polynomial identity failed at c={c}")
    print("Polynomial identity verified for all integer c in 0..1000")


if __name__ == "__main__":
    main()
