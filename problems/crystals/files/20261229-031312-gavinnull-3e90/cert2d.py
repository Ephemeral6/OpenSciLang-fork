"""Exact check of a 2D two-point (LP) lower bound for V(r) = r^-12 - 2 r^-6, each pair counted once.

Certificate: rational s > 0 and rational Laguerre coefficients a_0..a_D; q(k) = sum_j a_j L_j(k).
  w(k) = e^-k k q(k),  H(r) = int_0^inf J0(k r) w(k) dk  (positive definite on R^2 when w >= 0).
Closed form (Laplace transform of t^m J0): int_0^inf e^-k k^m J0(k r) dk = m! x^(m+1) P_m(x), x = (1+r^2)^(-1/2).
With q = sum_n c_n k^n:  H = sum_n c_n (n+1)! x^(n+2) P_(n+1)(x),  H(0) = sum_n c_n (n+1)!.
Checks, all in exact rational arithmetic (python-flint fmpq_poly / fmpz_poly):
  (A) q(k) >= 0 for k >= 0;
  (B) Q(x) := (1-x^2)^6 [V(s r) - H(r)] = s^-12 x^12 - 2 s^-6 x^6 (1-x^2)^3 - (1-x^2)^6 H  >= 0 on [0, 1].
Both by Descartes' rule of signs on Moebius-transformed intervals (Vincent-Collins-Akritas bisection);
a test passes only if every sub-interval has zero sign variations and no endpoint value is negative.
Then for any N distinct points in R^2: E/N >= -H(0)/2 (exact rational, printed rounded down).
usage: cert2d.py check CERT.json | make LP.json OUT.json [denominator_bits]
"""
import sys, json
from fractions import Fraction
from math import factorial
from flint import fmpq_poly, fmpz_poly, fmpq, fmpz

X = fmpq_poly([0, 1])


def laguerre_polys(D):
    L = [fmpq_poly([1]), fmpq_poly([1, -1])]
    for j in range(1, D):
        L.append(((2 * j + 1 - X) * L[j] - j * L[j - 1]) / (j + 1))
    return L[:D + 1]


def legendre_polys(M):
    P = [fmpq_poly([1]), X]
    for n in range(1, M):
        P.append(((2 * n + 1) * X * P[n] - n * P[n - 1]) / (n + 1))
    return P[:M + 1]


def as_fmpz(p):
    """positive integer multiple of a rational polynomial."""
    return fmpq_poly(p.coeffs()).numer() if isinstance(p, fmpz_poly) else p.numer()


def variations(cs):
    v, last = 0, 0
    for c in cs:
        c = int(c)
        if c == 0:
            continue
        sg = 1 if c > 0 else -1
        if last and sg != last:
            v += 1
        last = sg
    return v


def taylor_shift1(p):  # p(x+1), fmpz_poly
    return p(fmpz_poly([1, 1]))


def no_root_in(p, lo, hi, depth=0, maxdepth=60, stats=None):
    """True if integer poly p has no root in the open interval (lo, hi) (hi may be None = +inf)."""
    if stats is not None:
        stats["cells"] += 1; stats["depth"] = max(stats["depth"], depth)
    n = p.degree()
    if hi is None:
        # roots in (lo, inf): p(lo + x) for x > 0
        lo = Fraction(lo)
        q = as_fmpz(fmpq_poly(p.coeffs())(fmpq_poly([fmpq(lo.numerator, lo.denominator), 1])))
        if variations(q.coeffs()) == 0:
            return True
        if depth >= maxdepth:
            return False
        mid = max(Fraction(1), 2 * lo)
        return (no_root_in(p, lo, mid, depth + 1, maxdepth, stats) and point_ok(p, mid)
                and no_root_in(p, mid, None, depth + 1, maxdepth, stats))
    # (lo, hi): p(lo + (hi - lo) t), t in (0,1) -> x^n p(1/(1+x))
    lo, hi = Fraction(lo), Fraction(hi)
    pq = fmpq_poly(p.coeffs())(fmpq_poly([fmpq(lo.numerator, lo.denominator), fmpq((hi - lo).numerator, (hi - lo).denominator)]))
    pt = as_fmpz(pq)
    cs = pt.coeffs() + [0] * (n + 1 - len(pt.coeffs()))
    rev = fmpz_poly(list(reversed(cs)))
    q = taylor_shift1(rev)
    if variations(q.coeffs()) == 0:
        return True
    if depth >= maxdepth:
        return False
    mid = (lo + hi) / 2
    return (no_root_in(p, lo, mid, depth + 1, maxdepth, stats) and point_ok(p, mid)
            and no_root_in(p, mid, hi, depth + 1, maxdepth, stats))


def point_ok(p, t):
    t = Fraction(t)
    return fmpq_poly(p.coeffs())(fmpq(t.numerator, t.denominator)) > 0


def expD(D):
    cs, f = [], 1
    for m in range(D + 1):
        if m: f *= m
        cs.append(fmpq(1, f))
    return fmpq_poly(cs)


def build(cert):
    s = Fraction(cert["s"]); D = len(cert["a"]) - 1
    a = [Fraction(x) for x in cert["a"]]
    L = laguerre_polys(D)
    q = fmpq_poly([0])
    for j in range(D + 1):
        q += fmpq(a[j].numerator, a[j].denominator) * L[j]
    eps = Fraction(cert.get("eps", "0"))
    if eps:  # q += eps * e_D(k), e_D(k) = sum_{m<=D} k^m/m!  (>= 1 on [0, inf))
        q += fmpq(eps.numerator, eps.denominator) * expD(D)
    for m, e in cert.get("rho", []):  # q += e * k^m / m!  (e > 0 required; >= 0 on [0, inf))
        e = Fraction(e); assert e > 0
        q += fmpq(e.numerator, e.denominator) * X ** int(m) / fmpq(factorial(int(m)))
    c = [fmpq(x) for x in q.coeffs()]
    P = legendre_polys(D + 2)
    H = fmpq_poly([0]); H0 = fmpq(0); fact = 1
    for n in range(len(c)):
        fact *= (n + 1)
        H += c[n] * fact * X ** (n + 2) * P[n + 1]
        H0 += c[n] * fact
    s6 = fmpq(s.numerator, s.denominator) ** 6
    one = fmpq_poly([1, 0, -1])
    Q = X ** 12 / (s6 * s6) - 2 * X ** 6 * one ** 3 / s6 - one ** 6 * H
    return s, q, H, H0, Q


def check(cert):
    s, q, H, H0, Q = build(cert)
    print(f"degree of q: {q.degree()}, scale s = {s}, degree of Q: {Q.degree()}")
    ok = True
    # (A) q >= 0 on [0, inf)
    qi = as_fmpz(q)
    st = {"cells": 0, "depth": 0}
    A = (fmpq(qi.coeffs()[0]) > 0) and no_root_in(qi, 0, None, stats=st)
    print(f"(A) q(0) = {float(q(0)):.6e} > 0 and q has no root in (0, inf): {A}   [{st['cells']} cells, depth {st['depth']}]")
    ok &= A
    # (B) Q >= 0 on [0,1]; strip the factor x^m at x = 0
    cs = Q.coeffs(); m = 0
    while fmpq(cs[m]) == 0:
        m += 1
    Qs = fmpq_poly(cs[m:])
    Qi = as_fmpz(Qs)
    st = {"cells": 0, "depth": 0}
    B0 = fmpq(cs[m]) > 0
    B1 = Qs(1) > 0
    B = B0 and B1 and no_root_in(Qi, 0, 1, stats=st)
    print(f"(B) Q = x^{m} Qs, Qs(0) = {float(cs[m]):.6e} > 0, Qs(1) = {float(Qs(1)):.6e} > 0, no root in (0,1): {B}   [{st['cells']} cells, depth {st['depth']}]")
    ok &= B
    bound = -Fraction(int(H0.p), int(H0.q)) / 2
    num, den = bound.numerator, bound.denominator
    dig = 12
    rd = Fraction((num * 10 ** dig) // den, 10 ** dig)  # rounded down
    print(f"H(0) = {float(H0):.15f}")
    print(("VALID" if ok else "NOT VALID") + f": E/N >= {float(rd):.12f} (exact {bound.numerator}/{bound.denominator} rounded down to {dig} digits)")
    return ok, bound


def make(lpfile, out, bits=40):
    d = json.load(open(lpfile))
    den = 2 ** bits
    a = [str(Fraction(round(x * den), den)) for x in d["a"]]
    s = str(Fraction(d["s"]).limit_denominator(1000))
    # choose eps from min_k q(k)/e_D(k) on a fine grid (arb evaluation; the choice is not part of the proof)
    from flint import arb, ctx
    ctx.prec = 300
    eps0 = Fraction(round(d.get("eps_lp", 0.0) * 2 ** 80), 2 ** 80)
    cert = {"s": s, "a": a, "eps": str(eps0)}
    _, q, _, _, _ = build(cert)
    D = len(a) - 1
    e = expD(D)
    qa = [arb(fmpq(x)) for x in q.coeffs()]; ea = [arb(fmpq(x)) for x in e.coeffs()]
    def ev(cs, k):
        v = arb(0)
        for cc in reversed(cs):
            v = v * k + cc
        return v
    worst = 0.0
    kmax = max(500, 12 * D + 600)
    for i in range(1, 200001):
        k = arb(i) * kmax / 200000
        r = float((ev(qa, k) / ev(ea, k)).mid())
        worst = min(worst, r)
    eps = eps0
    if worst < 0:
        eps = eps0 + Fraction(-worst * 3).limit_denominator(2 ** 60) + Fraction(1, 2 ** 80)
    print(f"min q/e_D on grid = {worst:.3e}  -> eps = {float(eps):.3e}; H(0) increases by eps*(D+1)(D+2)/2 = {float(eps) * (D + 1) * (D + 2) / 2:.3e}")
    json.dump({"s": s, "a": a, "eps": str(eps), "note": f"from {lpfile}, a_j rounded to multiples of 2^-{bits}; q = sum a_j L_j + eps e_D"}, open(out, "w"), indent=0)


def make2(lpfile, out, bits=40):
    """Like make, but repairs small negative dips of q by terms e_m k^m/m! (H(0) cost (m+1) e_m) instead of eps*e_D.
    The repair is chosen on a floating-point grid; only the exact check decides validity."""
    import math
    from flint import arb, ctx
    ctx.prec = 300
    d = json.load(open(lpfile))
    den = 2 ** bits
    a = [str(Fraction(round(x * den), den)) for x in d["a"]]
    s = str(Fraction(d["s"]).limit_denominator(1000))
    eps0 = Fraction(round(d.get("eps_lp", 0.0) * 2 ** 80), 2 ** 80)
    cert = {"s": s, "a": a, "eps": str(eps0), "rho": []}
    _, q, _, _, _ = build(cert)
    D = len(a) - 1
    kmax = max(500, 12 * D + 600)
    ks = [Fraction(i * kmax, 400000) for i in range(400001)]
    qa = [arb(fmpq(x)) for x in q.coeffs()]
    def ev(k):
        v = arb(0); kk = arb(fmpq(k.numerator, k.denominator))
        for cc in reversed(qa):
            v = v * kk + cc
        return float(v.mid())
    import numpy as np
    qv = np.array([ev(k) for k in ks])
    kf = np.array([float(k) for k in ks])
    wgt = np.exp(-np.minimum(kf, 700.0))
    rho = {}
    for it in range(400):
        # most negative point relative to e^k (so that dips at large k are not ignored)
        j = int(np.argmin(np.minimum(qv, 0) * wgt))
        if qv[j] >= 0:
            break
        k0 = kf[j]; m = min(D, max(0, int(round(k0))))
        with np.errstate(divide="ignore"):
            bump = np.exp(m * np.log(kf) - math.lgamma(m + 1)) if m else np.ones_like(kf)
        e = 1.5 * (-qv[j]) / bump[j] + 1e-300
        rho[m] = rho.get(m, 0.0) + e
        qv = qv + e * bump
    cert["rho"] = [[m, str(Fraction(e * 1.01).limit_denominator(2 ** 90))] for m, e in sorted(rho.items())]
    cost = sum((m + 1) * e for m, e in rho.items())
    print(f"repair terms (m, e_m): {[(m, f'{e:.3e}') for m, e in sorted(rho.items())]};  H(0) increases by {cost:.3e}")
    cert["note"] = f"from {lpfile}, a_j rounded to multiples of 2^-{bits}; q = sum a_j L_j + eps e_D + sum_m rho_m k^m/m!"
    json.dump(cert, open(out, "w"), indent=0)


if __name__ == "__main__":
    if sys.argv[1] == "make2":
        make2(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 40)
        sys.exit(0)
    if sys.argv[1] == "check":
        cert = json.load(open(sys.argv[2]))
        ok, _ = check(cert)
        sys.exit(0 if ok else 1)
    elif sys.argv[1] == "make":
        make(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 40)
