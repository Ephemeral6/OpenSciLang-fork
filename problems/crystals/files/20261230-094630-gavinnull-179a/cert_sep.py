"""Exact certification of a separation lemma for periodic Lennard-Jones crystals
with at most N atoms per cell.  V(r) = r^-12 - 2 r^-6, energy per atom
E = (1/2) sum_{y != x} V(|x - y|) averaged over the N atoms of a cell.

f(s) = sum_k c_k x^k, x = 1/(1 + s/beta), s = |y|^2 (c_k, beta, s0 rational).
Fourier transform in R^3 of (1 + |y|^2/beta)^-k is pi^2 beta^{3/2} e^{-z} p_k(z),
z = sqrt(beta)|xi|,
  p_k(z) = 2^{2-k}/(k-1)! sum_{j=0}^{k-2} (k-2+j)!/(j!(k-2-j)!) 2^{-j} z^{k-2-j}
(half-integer Bessel K).  Checks, all in exact rational arithmetic (sympy,
Sturm sequences via Poly.count_roots):
  (A) P(z) = sum c_k p_k(z) > 0 on [0, inf)            => f is positive definite
  (B) G2(x) = [x^6 - 2 b^3 x^3 (1-x)^3 - b^6 (1-x)^6 f] / x^2 > 0 on [0, 1]
                                                       => V(s) > f(s) for all s > 0
  (C) G(x) - kappa b^6 (1-x)^6 > 0 on [x0, 1], x0 = 1/(1+s0/b),
      kappa = N (f(0)/2 - 861/100)                     => V - f > kappa on (0, s0]
Then for a crystal with N atoms per cell: 2N E = sum_{i,j} sum'_v V >= -N f(0)
+ sum' (V - f) >= -N f(0) + 2 (V - f)(s) if some squared distance s occurs,
so s <= s0 implies E > -f(0)/2 + kappa/N = -8.61.

usage: python3 cert_sep.py cand.json N s0 [denominator_exponent]
   or: python3 cert_sep.py cert.json        (re-check a stored exact certificate)
"""
import sys, json
from fractions import Fraction as Fr
from math import factorial
import sympy as sp

z, x = sp.symbols('z x')


def pk(k):
    n = k - 2
    return sum(sp.Rational(2) ** (2 - k) / factorial(k - 1) *
               sp.Rational(factorial(n + j), factorial(j) * factorial(n - j)) *
               sp.Rational(1, 2 ** j) * z ** (n - j) for j in range(n + 1))


def check(cert):
    N = cert["N"]; s0 = sp.Rational(cert["s0"]); b = sp.Rational(cert["beta"])
    ks = cert["ks"]; c = {k: sp.Rational(v) for k, v in zip(ks, cert["c"])}
    assert min(ks) >= 2
    f0 = sum(c.values())
    kap = N * (f0 / 2 - sp.Rational(861, 100))
    fx = sum(c[k] * x ** k for k in ks)
    out = {}
    # (A)
    P = sp.Poly(sp.expand(sum(c[k] * pk(k) for k in ks)), z)
    out["A_P0"] = P.eval(0); out["A_lead"] = P.LC()
    out["A_roots_0_inf"] = P.count_roots(0, None)
    okA = P.eval(0) > 0 and P.LC() > 0 and out["A_roots_0_inf"] == 0
    # (B)
    G = sp.expand(x ** 6 - 2 * b ** 3 * x ** 3 * (1 - x) ** 3 - b ** 6 * (1 - x) ** 6 * fx)
    Gp = sp.Poly(G, x)
    mlow = min(m[0] for m in Gp.monoms())          # largest power of x dividing G
    G2 = sp.Poly(sp.cancel(G / x ** mlow), x)
    out["B_G2_at0"] = G2.eval(0); out["B_G2_at1"] = G2.eval(1)
    out["B_roots_0_1"] = G2.count_roots(0, 1)
    okB = G2.eval(0) > 0 and G2.eval(1) > 0 and out["B_roots_0_1"] == 0
    # (C)
    x0 = 1 / (1 + s0 / b)
    Gk = sp.Poly(sp.expand(G - kap * b ** 6 * (1 - x) ** 6), x)
    out["C_x0"] = x0; out["C_at_x0"] = Gk.eval(x0); out["C_at1"] = Gk.eval(1)
    out["C_roots_x0_1"] = Gk.count_roots(x0, 1)
    okC = Gk.eval(x0) > 0 and Gk.eval(1) > 0 and out["C_roots_x0_1"] == 0
    # margin at s0 (exact value, printed as float): (V - f - kappa)(s0)
    Vs0 = s0 ** -6 - 2 * s0 ** -3
    marg = Vs0 - fx.subs(x, x0) - kap
    print(f"(G divided by x^{mlow})")
    print(f"N = {N}, s0 = {s0}, beta = {b}, k = {ks[0]}..{ks[-1]}, deg P = {P.degree()}, deg G2 = {G2.degree()}")
    print(f"f(0) = {float(f0):.12f}   (two-point bound -f(0)/2 = {float(-f0/2):.9f})")
    print(f"kappa = N (f(0)/2 - 8.61) = {float(kap):.12f}")
    print(f"(A) P(0) = {float(out['A_P0']):.6e}, lead = {float(out['A_lead']):.3e}, "
          f"roots in [0,inf) = {out['A_roots_0_inf']}: {okA}")
    print(f"(B) G2(0) = {float(out['B_G2_at0']):.6e}, G2(1) = {out['B_G2_at1']}, "
          f"roots in [0,1] = {out['B_roots_0_1']}: {okB}")
    print(f"(C) x0 = {x0}, G_kappa(x0) = {float(out['C_at_x0']):.6e}, roots in [x0,1] = "
          f"{out['C_roots_x0_1']}: {okC};  (V-f-kappa)(s0) = {float(marg):.9f}")
    ok = okA and okB and okC
    print("VALID" if ok else "NOT VALID",
          f": N <= {N} atoms per cell and some squared distance <= {s0}  =>  E > -8.61" if ok else "")
    return ok, P, G2, Gk, x0


def make(cand, N, s0, e):
    D = 2 ** e
    c = [Fr(round(Fr(str(v)) * D), D) for v in cand["c"]]
    ks = list(range(cand["kmin"], cand["kmax"] + 1))
    beta = Fr(str(cand["beta"])).limit_denominator(1000)
    return {"N": N, "s0": str(Fr(s0).limit_denominator(10 ** 6)), "beta": str(beta),
            "ks": ks, "c": [str(v) for v in c]}


if __name__ == "__main__":
    d = json.load(open(sys.argv[1]))
    if "ks" not in d:
        N = int(sys.argv[2]); s0 = sys.argv[3]; e = int(sys.argv[4]) if len(sys.argv) > 4 else 40
        cert = make(d, N, s0, e)
        ok = check(cert)[0]
        if ok:
            name = f"cert_N{N}_s{s0}.json".replace("/", "_")
            json.dump(cert, open(name, "w"), indent=1); print("wrote", name)
    else:
        if len(sys.argv) > 2:      # override N / s0 (negative controls)
            d["N"] = int(sys.argv[2]); d["s0"] = sys.argv[3]
        check(d)
