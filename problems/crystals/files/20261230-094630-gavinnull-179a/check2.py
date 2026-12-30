"""Second, independent check of a separation certificate (python-flint).

Independent of cert_sep.py: the Fourier polynomial is built from the Bessel
recurrence g_{n+1} = z^2 g_{n-1} + (2n+1) g_n, g_0 = 1, g_1 = 1 + z
(g_n(z) = sqrt(2/pi) e^z z^{n+1/2} K_{n+1/2}(z)), so that the 3D Fourier transform
of (1+|y|^2/beta)^-k is pi^2 beta^{3/2} e^{-z} 2^{2-k} g_{k-2}(z)/(k-1)!.
Polynomials are fmpq_poly; roots are isolated with Arb (fmpz_poly.complex_roots).
A root ball counts as harmless if its imaginary part excludes 0 or its real
part misses the interval; otherwise the check fails.

usage: python3 check2.py cert.json [N s0]
"""
import sys, json
from fractions import Fraction as Fr
from math import factorial
import flint
from flint import fmpq, fmpq_poly, fmpz_poly, arb

flint.ctx.prec = 512


def Q(v):
    v = Fr(v); return fmpq(v.numerator, v.denominator)


def no_root(p, lo, hi):
    """True if the fmpq_poly p has no real root in [lo, hi] (hi=None: +inf)."""
    den = p.denom()
    zp = fmpz_poly([int(c * den) for c in p.coeffs()])
    for r, m in zp.complex_roots():
        im = r.imag; re = r.real
        if not im.contains(0):
            continue
        if hi is not None and re > arb(hi):
            continue
        if re < arb(lo):
            continue
        return False
    return True


def main():
    d = json.load(open(sys.argv[1]))
    N = int(sys.argv[2]) if len(sys.argv) > 2 else d["N"]
    s0 = Q(sys.argv[3] if len(sys.argv) > 3 else d["s0"]); b = Q(d["beta"])
    ks = d["ks"]; c = {k: Q(v) for k, v in zip(ks, d["c"])}
    z = fmpq_poly([0, 1]); x = fmpq_poly([0, 1]); one = fmpq_poly([1])
    g = [one, one + z]
    while len(g) < max(ks) - 1:
        n = len(g) - 1
        g.append(z * z * g[n - 1] + (2 * n + 1) * g[n])
    P = sum((c[k] * fmpq(2) ** (2 - k) / factorial(k - 1) * g[k - 2] for k in ks), fmpq_poly([0]))
    f = sum((c[k] * x ** k for k in ks), fmpq_poly([0]))
    f0 = sum(c.values())
    kap = N * (f0 / 2 - fmpq(861, 100))
    G = x ** 6 - 2 * b ** 3 * x ** 3 * (1 - x) ** 3 - b ** 6 * (1 - x) ** 6 * f
    m = 0
    while G.coeffs()[m] == 0:
        m += 1
    G2 = fmpq_poly(G.coeffs()[m:])
    Gk = G - kap * b ** 6 * (1 - x) ** 6
    x0 = 1 / (1 + s0 / b)
    okA = P(0) > 0 and P.coeffs()[-1] > 0 and no_root(P, 0, None)
    okB = G2(0) > 0 and G2(1) > 0 and no_root(G2, 0, 1)
    okC = Gk(x0) > 0 and Gk(1) > 0 and no_root(Gk, x0, 1)
    print(f"check2: N = {N}, s0 = {s0}, f(0) = {float(Fr(int(f0.p), int(f0.q))):.12f}, "
          f"kappa = {float(Fr(int(kap.p), int(kap.q))):.12f}")
    print(f"  (A) Fourier polynomial positive on [0,inf): {okA}")
    print(f"  (B) V - f > 0 for all s > 0 (G/x^{m} positive on [0,1]): {okB}")
    print(f"  (C) V - f > kappa on (0, s0]: {okC}")
    print("  check2 VALID" if (okA and okB and okC) else "  check2 NOT VALID")


main()
