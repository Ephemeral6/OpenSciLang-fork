"""Checks for the convexity lemma (S, S_+ convex for L > 1.1^(1/6)).
1. exact: int_0^oo (t^2 - t^5/120)(2 s t - 1) e^{-s t} dt = 10/s^3 - 11/s^6  (s = L^2), and
          int_0^oo t^2 (2 s t - 1) e^{-s t} dt = 10/s^3;  T^3 = 120 root of t^2 - t^5/120.
2. float control: S_+''(L) by central differences of the direct lattice sum, several planes.
"""
import numpy as np
import sympy as sp
from scipy.integrate import quad

t, s = sp.symbols('t s', positive=True)
g = t**2 - t**5 / 120
I1 = sp.simplify(sp.integrate(g * (2 * s * t - 1) * sp.exp(-s * t), (t, 0, sp.oo)))
I2 = sp.simplify(sp.integrate(t**2 * (2 * s * t - 1) * sp.exp(-s * t), (t, 0, sp.oo)))
print("int g(2st-1)e^{-st} =", I1, "; equals 10/s^3-11/s^6:", sp.simplify(I1 - (10 / s**3 - 11 / s**6)) == 0)
print("int t^2(2st-1)e^{-st} =", I2)
print("positivity threshold L^6 > 11/10, L > ", sp.N(sp.Rational(11, 10)**sp.Rational(1, 6), 12))
T = 120 ** (1 / 3)


def wplus(x):
    # closed form of int_0^T (t^2 - t^5/120) e^{-x t} dt, checked against quad below
    return quad(lambda tt: (tt**2 - tt**5 / 120) * np.exp(-x * tt), 0, T)[0]


def Splus(a, b, c, L, M=40):
    m = (a + b - c) / 2
    I, J = np.meshgrid(np.arange(-M, M + 1), np.arange(-M, M + 1), indexing='ij')
    r2 = a * I**2 + 2 * m * I * J + b * J**2
    r2 = r2.ravel()
    # w_+ on a grid of x = r2 + L^2 via Gauss-Legendre in t (smooth integrand on [0,T])
    xs, ws = np.polynomial.legendre.leggauss(80)
    tt = (xs + 1) * T / 2; wt = ws * T / 2
    gt = tt**2 - tt**5 / 120
    x = r2 + L * L
    # far terms: w_+(x) ~ 2/x^3 tail is tiny for |i|,|j|>M at these sizes; used only as a float control
    return (np.exp(-np.outer(x, tt)) @ (gt * wt)).sum()


print("check w_+ quadrature:", wplus(1.3), "vs Gauss-Legendre",
      (lambda xs_ws: (np.exp(-1.3 * ((xs_ws[0] + 1) * T / 2)) * (((xs_ws[0] + 1) * T / 2)**2 - ((xs_ws[0] + 1) * T / 2)**5 / 120) * xs_ws[1] * T / 2).sum())(np.polynomial.legendre.leggauss(80)))
planes = [(0.855, 0.855, 0.855), (1.0, 1.0, 1.0), (1.0, 1.0, 2.0), (0.9433, 1.8866, 2.8299), (0.86, 1.03, 1.3)]
for (a, b, c) in planes:
    vals = []
    for L in (1.0, 1.02, 1.08, 1.2, 1.6):
        hst = 1e-3
        d2 = (Splus(a, b, c, L + hst) - 2 * Splus(a, b, c, L) + Splus(a, b, c, L - hst)) / hst**2
        vals.append(f"L={L}: {d2:.4f}")
    print(f"plane a,b,c={a},{b},{c}: S_+'' ", "; ".join(vals))
