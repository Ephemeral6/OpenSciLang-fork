"""Floating-point controls (not part of the proof).
1. Fourier formula: 4 pi int_0^inf r^2 (1+r^2/beta)^-k sin(xi r)/(xi r) dr
   versus pi^2 beta^{3/2} e^{-z} p_k(z), z = sqrt(beta) xi.
2. For a certificate: V - f and the radial Fourier transform of f by quadrature
   at sample points; the ratio f(y)/f(0) >= min sinc = -0.2172336.
usage: python3 control_ft.py cert.json
"""
import sys, json
from fractions import Fraction as Fr
from math import factorial
import mpmath as mp
mp.mp.dps = 30


def pk(k, z):
    n = k - 2
    return sum(mp.mpf(2) ** (2 - k) / factorial(k - 1) * mp.mpf(factorial(n + j)) /
               (factorial(j) * factorial(n - j)) / mp.mpf(2) ** j * z ** (n - j) for j in range(n + 1))


def ft_quad(fun, xi):
    g = lambda r: 4 * mp.pi * r ** 2 * fun(r) * (mp.sin(xi * r) / (xi * r) if xi > 0 else 1)
    return mp.quadosc(g, [0, mp.inf], omega=xi) if xi > 0 else mp.quad(g, [0, mp.inf])


print("1. Fourier formula for (1+r^2/beta)^-k")
for beta in (mp.mpf(2), mp.mpf(4)):
    for k in (2, 3, 7, 12):
        for xi in (mp.mpf("0.5"), mp.mpf("2.3")):
            num = ft_quad(lambda r: (1 + r ** 2 / beta) ** (-k), xi)
            z = mp.sqrt(beta) * xi
            ana = mp.pi ** 2 * beta ** 1.5 * mp.e ** (-z) * pk(k, z)
            print(f"  beta={beta} k={k:2d} xi={xi}: quad {mp.nstr(num, 15)}  formula {mp.nstr(ana, 15)}  "
                  f"rel diff {mp.nstr(abs(num / ana - 1), 3)}")
if len(sys.argv) > 1:
    d = json.load(open(sys.argv[1]))
    b = mp.mpf(Fr(d["beta"]).numerator) / Fr(d["beta"]).denominator
    cs = {k: mp.mpf(Fr(v).numerator) / Fr(v).denominator for k, v in zip(d["ks"], d["c"])}
    f = lambda s: sum(ck * (1 + s / b) ** (-k) for k, ck in cs.items())
    f0 = f(0)
    print(f"2. certificate {sys.argv[1]}: f(0) = {mp.nstr(f0, 15)}")
    for r in ("0.80", "0.8485", "0.9", "1.0", "1.1", "1.414", "1.7", "2.0", "3.0", "10"):
        r = mp.mpf(r); s = r * r
        print(f"  r = {mp.nstr(r, 5):6s}: V - f = {mp.nstr(s ** -6 - 2 * s ** -3 - f(s), 10):>16s}   f/f(0) = {mp.nstr(f(s) / f0, 6)}")
    for xi in ("0.3", "1", "3", "6", "9", "12"):
        xi = mp.mpf(xi)
        num = ft_quad(lambda r: f(r * r), xi)
        z = mp.sqrt(b) * xi
        ana = mp.pi ** 2 * b ** 1.5 * mp.e ** (-z) * sum(ck * pk(k, z) for k, ck in cs.items())
        print(f"  xi = {mp.nstr(xi, 3):4s}: FT by quadrature {mp.nstr(num, 12):>20s}, formula {mp.nstr(ana, 12):>20s}")
