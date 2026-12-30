#!/usr/bin/env python3
"""Checks for the convexity step of Bai's separable majorant ("A separable
majorant": S_+(L) and S(L) convex for L >= 1.08).

Part 1 (exact, sympy): the three integrals used in the paper argument and
        1.08^6 > 11/10.
Part 2 (numerical control, mpmath 30 digits): for several reduced planar
        lattices and heights L, the second derivatives S''(L), S_+''(L) from
        direct lattice sums, the Poisson (theta) integral for S_+ and S_+'',
        and the theta lower bounds of the paper argument.
usage: python3 conv.py
"""
import sympy as sp
import mpmath as mp

# ---------------- Part 1: exact identities ----------------
t, x, L = sp.symbols('t x L', positive=True)
phi = t**2 - t**5 / 120
I1 = sp.simplify(sp.integrate(phi * sp.exp(-x * t), (t, 0, sp.oo)))
I2 = sp.simplify(sp.integrate((2 * L**2 * t - 1) * phi * sp.exp(-L**2 * t), (t, 0, sp.oo)))
I3 = sp.simplify(sp.integrate((2 * L**2 * t - 1) * t**2 * sp.exp(-L**2 * t), (t, 0, sp.oo)))
print("int_0^oo (t^2-t^5/120) e^{-xt} dt =", I1, "; equals 2x^-3 - x^-6:",
      sp.simplify(I1 - (2 / x**3 - 1 / x**6)) == 0)
print("int_0^oo (2L^2 t-1)(t^2-t^5/120) e^{-L^2 t} dt =", I2, "; equals 10L^-6-11L^-12:",
      sp.simplify(I2 - (10 / L**6 - 11 / L**12)) == 0)
print("int_0^oo (2L^2 t-1) t^2 e^{-L^2 t} dt =", I3, "; equals 10L^-6:",
      sp.simplify(I3 - 10 / L**6) == 0)
print("1.08^6 =", sp.Rational(108, 100)**6, "> 11/10:", sp.Rational(108, 100)**6 > sp.Rational(11, 10),
      "; (11/10)^(1/6) =", sp.N(sp.Rational(11, 10)**sp.Rational(1, 6), 12))
Tc = sp.Rational(120)**sp.Rational(1, 3)
print("T = 120^(1/3) =", sp.N(Tc, 12), "; t0 = 1/(2L^2) at L=1.08:", sp.N(1 / (2 * sp.Rational(108, 100)**2), 12),
      "< T:", 1 / (2 * sp.Rational(108, 100)**2) < Tc)

# ---------------- Part 2: numerical control ----------------
mp.mp.dps = 30
T = mp.cbrt(120)


def In(n, xx):
    """int_0^T t^n e^{-xx t} dt"""
    return mp.gammainc(n + 1, 0, xx * T) / xx**(n + 1)


def wp_d(xx):
    """w_+'(x), w_+''(x)"""
    return -(In(3, xx) - In(6, xx) / 120), In(4, xx) - In(7, xx) / 120


def lattice(a, b, m, R):
    pts = []
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            pts.append(a * i * i + b * j * j + 2 * m * i * j)
    return pts


def theta(a, b, m, tt, R=12):
    D = a * b - m * m
    ga, gb, gm = b / D, a / D, -m / D          # dual Gram = G^{-1}
    s = mp.mpf(0)
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            s += mp.exp(-mp.pi**2 * (ga * i * i + gb * j * j + 2 * gm * i * j) / tt)
    return s


def direct(a, b, m, LL, R=40):
    S2 = mp.mpf(0)
    Sp2 = mp.mpf(0)
    Sp0 = mp.mpf(0)
    for r2 in lattice(a, b, m, R):
        xx = r2 + LL**2
        S2 += 2 * (-6 * xx**-4) + 4 * LL**2 * (24 * xx**-5)
        d1, d2 = wp_d(xx)
        Sp2 += 2 * d1 + 4 * LL**2 * d2
        Sp0 += In(2, xx) - In(5, xx) / 120
    return S2, Sp2, Sp0


cases = [(1, 1, mp.mpf(1) / 2), (1, 1, 0), (mp.mpf('0.855'), mp.mpf('1.032'), mp.mpf('0.3')),
         (mp.mpf('0.72'), 2, mp.mpf('0.36')), (2, 2, 1)]
print("\nlattice (a,b,m)  L   S''(direct)   lower bound   S_+''(direct)  S_+''(theta int)  lower bound   S_+(direct)  S_+(theta int)")
ok = True
for a, b, m in cases:
    a, b, m = mp.mpf(a), mp.mpf(b), mp.mpf(m)
    A = mp.sqrt(a * b - m * m)
    for LL in [mp.mpf('1.08'), mp.mpf('1.2'), mp.mpf('1.5'), mp.mpf('2.0')]:
        S2, Sp2, Sp0 = direct(a, b, m, LL)
        t0 = 1 / (2 * LL**2)
        th0 = theta(a, b, m, t0)
        lbS = 2 * mp.pi / A * th0 * 10 / LL**6
        lbP = 2 * mp.pi / A * th0 * (10 / LL**6 - 11 / LL**12)
        intP2 = 2 * mp.pi / A * mp.quad(lambda tt: (2 * LL**2 * tt - 1) * (tt**2 - tt**5 / 120)
                                         * mp.exp(-LL**2 * tt) * theta(a, b, m, tt), [0, t0, 1, T])
        intP0 = mp.pi / A * mp.quad(lambda tt: (tt - tt**4 / 120) * mp.exp(-LL**2 * tt)
                                     * theta(a, b, m, tt), [0, 1, T])
        good = S2 >= lbS > 0 and Sp2 >= lbP > 0
        ok &= bool(good)
        print(f"({float(a):.3f},{float(b):.3f},{float(m):.3f}) {float(LL):.2f}  {float(S2):.6f}  {float(lbS):.6f}"
              f"  {float(Sp2):.6f}  {float(intP2):.6f}  {float(lbP):.6f}  {float(Sp0):.6f}  {float(intP0):.6f}")
print("all direct second derivatives >= theta lower bounds > 0:", ok)
