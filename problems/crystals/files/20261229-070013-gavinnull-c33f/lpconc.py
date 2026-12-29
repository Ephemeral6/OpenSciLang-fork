"""Pair-distance concentration from a 2D two-point certificate (record 20261229-031312-gavinnull-3e90).

For G(y) = H(|y|/s) <= V(|y|), G positive definite, and any N distinct points in R^2:
    sum_{i<j} (V - G)(r_ij) <= E + N H(0)/2.
So if E/N <= E_tri + eps, then (1/N) sum_{i<j} (V-G)(r_ij) <= eps + g with g = E_tri + H(0)/2.
This program builds H exactly from the certificate (own implementation of the documented closed form),
and proves V - G >= m on given distance intervals: P(x) = Q(x) - m (1-x^2)^6 has no root on the
corresponding x-interval (Arb-certified root isolation of the integer polynomial) and P > 0 at one point.
usage: python3 lpconc.py CERT.json profile | prove   (prove reads the interval list below)
"""
import sys, json
from fractions import Fraction
from math import factorial
from flint import fmpq_poly, fmpq, arb, ctx

X = fmpq_poly([0, 1])


def fq(x):
    x = Fraction(x)
    return fmpq(x.numerator, x.denominator)


def build(cert):
    s = Fraction(cert["s"]); a = [Fraction(t) for t in cert["a"]]; D = len(a) - 1
    L = [fmpq_poly([1]), fmpq_poly([1, -1])]
    for j in range(1, D):
        L.append(((2 * j + 1 - X) * L[j] - j * L[j - 1]) / (j + 1))
    q = fmpq_poly([0])
    for j in range(D + 1):
        q += fq(a[j]) * L[j]
    eps = Fraction(cert.get("eps", "0"))
    if eps:
        q += fq(eps) * fmpq_poly([fmpq(1, factorial(m)) for m in range(D + 1)])
    for m, e in cert.get("rho", []):
        q += fq(e) * X ** int(m) / factorial(int(m))
    c = q.coeffs()
    P = [fmpq_poly([1]), X]
    for n in range(1, len(c) + 1):
        P.append(((2 * n + 1) * X * P[n] - n * P[n - 1]) / (n + 1))
    H = fmpq_poly([0]); H0 = fmpq(0)
    for n, cn in enumerate(c):
        H += fmpq(cn) * factorial(n + 1) * X ** (n + 2) * P[n + 1]
        H0 += fmpq(cn) * factorial(n + 1)
    one = 1 - X * X
    Q = fq(s) ** -12 * X ** 12 - 2 * fq(s) ** -6 * X ** 6 * one ** 3 - one ** 6 * H
    return s, H, H0, Q, q


def xof(rho, s):   # x = (1 + (rho/s)^2)^(-1/2); returned as arb
    r = arb(fq(rho)) / arb(fq(s))
    return 1 / (1 + r * r).sqrt()


def VmG(Q, s, rho):
    x = xof(rho, s)
    return _ev(Q, x) / (1 - x * x) ** 6


def _ev(p, x):
    r = arb(0)
    for c in reversed(p.coeffs()):
        r = r * x + arb(fmpq(c))
    return r


def no_root(P, xlo, xhi):
    """True if the integer polynomial P has no real root in [xlo, xhi] (Arb root isolation)."""
    for z, mult in P.complex_roots():
        re, im = z.real, z.imag
        if im.contains(0):     # possibly real
            if not (re < xlo or re > xhi):
                return False
    return True


if __name__ == "__main__":
    ctx.prec = 3000
    cert = json.load(open(sys.argv[1]))
    s, H, H0, Q, q = build(cert)
    # E_tri = [-3.382123478611066301976 +/- 4.8e-22] (cert_local2d.py ref), so E_tri < -3.382123478611066301
    g_hi = Fraction(-3382123478611066301, 10**18) + Fraction(int(H0.p), int(H0.q)) / 2
    print(f"H(0) = {arb(H0).str(25)}; -H(0)/2 = {arb(-H0 / 2).str(25)}")
    gd = str(-((-g_hi * 10**17) // 1))     # ceil(g_hi * 1e17), exact; g_hi is about 5.08e-5
    assert len(gd) == 13
    print(f"g = E_tri + H(0)/2 <= {gd[0]}.{gd[1:]}e-05 (rounded up)")
    if sys.argv[2] == "profile":
        import numpy as np
        prev = None
        for rho in np.arange(0.80, 4.0001, 0.0025):
            v = float(VmG(Q, s, Fraction(rho).limit_denominator(10**6)).mid())
            print(f"{rho:.4f} {v:.6e}")
    elif sys.argv[2] == "recheck":
        # own re-check of the certificate conditions: (A) q >= 0 on [0, inf), (B) Q >= 0 on [0, 1]
        qz = q.numer()
        # every real root lies in [-B, B] with the Cauchy bound B = 1 + max|c_i/c_n|
        cs = [abs(int(c)) for c in qz.coeffs()]
        cauchy = 1 + max(cs[:-1]) // cs[-1] + 1
        okA = (q(0) > 0) and no_root(qz, arb(0), arb(cauchy))
        Qc = Q.coeffs(); assert all(c == 0 for c in Qc[:3])
        Qs = fmpq_poly(Qc[3:]).numer()
        okB = (Qs(0) > 0) and no_root(Qs, arb(0), arb(1))
        print(f"(A) q(0)>0, no real root of q in [0, B], Cauchy root bound B = {float(cauchy):.3g}: {okA}")
        print(f"(B) Q = x^3 Qs, Qs(0)>0, no real root of Qs in [0,1]: {okB}")
    elif sys.argv[2] == "control":
        import mpmath as mp
        mp.mp.dps = 50
        qc = [mp.mpf(int(c.p)) / int(c.q) for c in q.coeffs()]
        def qk(k):
            return mp.polyval(qc[::-1], k)
        for rr in ("1/2", "1", "2"):
            r = Fraction(rr)
            num = mp.quad(lambda k: mp.besselj(0, k * mp.mpf(r.numerator) / r.denominator) * mp.exp(-k) * k * qk(k),
                          [0, 20, 40, 60, 80, 100, 150, 250, mp.inf])
            x = 1 / (1 + arb(fq(r)) ** 2).sqrt()
            print(f"H({rr}): closed form {_ev(H, x).str(15)}, quadrature {mp.nstr(num, 15)}")
    elif sys.argv[2] == "prove":
        ivs = json.load(open(sys.argv[3]))
        one6 = (1 - X * X) ** 6
        for (r0, r1, m) in ivs:
            r0, r1, m = Fraction(r0), Fraction(r1), Fraction(m)
            # x is decreasing in rho; [r0, r1] maps to [x(r1), x(r0)]; r0 = 0 means x up to 1
            xhi = arb(1) if r0 == 0 else xof(r0, s)
            xlo = xof(r1, s)
            Pm = Q - fq(m) * one6
            Pz = Pm.numer()
            ok = no_root(Pz, arb(xlo.lower()), arb(xhi.upper()))
            mid = (r0 + r1) / 2
            pos = VmG(Q, s, mid) - arb(fq(m)) > 0
            print(f"V - G >= {m} on [{r0}, {r1}]: no root={ok}, positive at {mid}={pos}  ->  {'PROVED' if ok and pos else 'FAILED'}")
