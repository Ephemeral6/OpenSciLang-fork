"""Own check of lj-fixed-80 as reviewed in 20261226-100203-gavinnull-5509 (L43).

Lower bound: lower.json with the same exact machinery as lp.py (Descartes bisection + flint arb roots).
Upper bound on L(80,2): rows rebuilt from my own derivation,
  B_j(k) = sum_i (-1)^(j+i) 2^i C(j,i) k^i/(i+3)!  =>  int e^{-(1-iu)k} k^3 B_j dk = (1+iu)^j/(1-iu)^(j+4) = t^2 e^{i(j+2)theta},
  h(u) = 2 t^3 sum_j a_j U_{j+1}(x), x = cos theta, theta = 2 arctan u, t = (1+x)/2, C = h(0)/2 = sum (j+2) a_j.
  'k' rows: -6 p(k) <= 0 ; 'x' rows: sum_j a_j U_{j+1}(x) <= z (t^3 z/2 - 1), z = 1/(s^6 (1-t)^3); at x=-1 the limit -1/s^6.
  U_m(x) = Im[(x + i sqrt(1-x^2))^(m+1)]/sqrt(1-x^2) = sum_q C(m+1, 2q+1) x^(m-2q) (x^2-1)^q, exact for rational x.
  Weak duality with dual weights w >= 0: e = c + A^T w, M = w^T b, |a_j| <= 2 C D^6 (D = d+3), delta = 2 D^6 sum|e_j|,
  so -C <= M/(1+delta) for every feasible a, i.e. L(80,2) <= M/(1+delta).
"""
import json
import math
import sys
from fractions import Fraction as Fr

import mpmath as mp

import lp


def U(m, x):
    """Chebyshev U_m at rational x, from Im[(x + i sqrt(1-x^2))^(m+1)]/sqrt(1-x^2)."""
    return sum(math.comb(m + 1, 2 * q + 1) * x ** (m - 2 * q) * (x * x - 1) ** q for q in range(m // 2 + 1))


def B(j, k):
    return sum((-1) ** (j + i) * 2 ** i * math.comb(j, i) * k ** i / math.factorial(i + 3) for i in range(j + 1))


def rows(dual, d, s):
    A, b, w = [], [], []
    for kind, pt, wt in dual:
        pt, wt = Fr(pt), Fr(wt)
        assert wt >= 0
        if kind == "k":
            assert pt >= 0
            A.append([-6 * B(j, pt) for j in range(d + 1)]); b.append(Fr(0))
        else:
            assert -1 <= pt < 1
            t = (1 + pt) / 2
            A.append([U(j + 1, pt) for j in range(d + 1)])
            if pt == -1:
                b.append(-Fr(1) / s ** 6)
            else:
                z = 1 / (s ** 6 * (1 - t) ** 3)
                b.append(z * (t ** 3 * z / 2 - 1))
        w.append(wt)
    return A, b, w


def dual_bound(A, b, w, d):
    D = d + 3
    c = [Fr(j + 2) for j in range(d + 1)]
    e = [c[j] + sum(w[i] * A[i][j] for i in range(len(w))) for j in range(d + 1)]
    M = sum(w[i] * b[i] for i in range(len(w)))
    delta = 2 * Fr(D) ** 6 * sum(abs(x) for x in e)
    return M / (1 + delta), M, delta


def basis_identity_check(d, u):
    """Exact check at rational u: monomial integral of e^{-k}k^4 B_j sinc(ku) equals 2 t^3 U_{j+1}(x)."""
    t = 1 / (1 + u * u)
    x = 2 * t - 1
    ok = True
    for j in range(d + 1):
        # h_j(u) from monomials: B_j = sum b_i k^i -> sum b_i (i+3)! Im[(1+iu)^(i+4)] / (u (1+u^2)^(i+4))
        val = Fr(0)
        for i in range(j + 1):
            bi = Fr((-1) ** (j + i) * 2 ** i * math.comb(j, i), math.factorial(i + 3))
            m = i + 4
            im = sum(math.comb(m, 2 * q + 1) * (-1) ** q * u ** (2 * q + 1) for q in range((m - 1) // 2 + 1))
            val += bi * math.factorial(i + 3) * im / (u * (1 + u * u) ** m)
        ok &= val == 2 * t ** 3 * U(j + 1, x)
    return ok


def monomial(a, d):
    """p = sum a_j B_j -> monomial coefficients (not needed for the bound; used only for a cross-check)."""
    out = [Fr(0)] * (d + 1)
    for j in range(d + 1):
        for i in range(j + 1):
            out[i] += a[j] * Fr((-1) ** (j + i) * 2 ** i * math.comb(j, i), math.factorial(i + 3))
    return out


def show(x, n=25):
    return mp.nstr(mp.mpf(x.numerator) / x.denominator, n)


if __name__ == "__main__":
    mp.mp.dps = 50
    low_path, up_path = sys.argv[1], sys.argv[2]
    s, p = lp.load(low_path)
    print(f"== lower.json: s = {s}, deg p = {len(p) - 1}")
    okA, okB, bnd, G = lp.check(s, p, "lower.json")
    print("   exact bound -C =", show(bnd), "; floor to 9 decimals:", math.floor(bnd * 10 ** 9) / 10 ** 9)
    print("== lower.json controls")
    for label, s2, p2 in [("p*(1+1e-12)", s, [a * (1 + Fr(1, 10 ** 12)) for a in p]), ("p*(1-1e-12)", s, [a * (1 - Fr(1, 10 ** 12)) for a in p]),
                          ("s=2+1e-9", s + Fr(1, 10 ** 9), p), ("p(k)-1e-4", s, [p[0] - Fr(1, 10 ** 4)] + p[1:])]:
        a_, b_, bb, _ = lp.check(s2, p2, label, verbose=False)
        print(f"   {label}: (A) {'holds' if a_ else 'FAILS'}, (B) {'holds' if b_ else 'FAILS'}")

    up = json.load(open(up_path, encoding="utf-8"))
    d, s_up = up["d"], Fr(up["s"])
    A, b, w = rows(up["dual"], d, s_up)
    print(f"== upper.json: d = {d}, s = {s_up}, rows = {len(w)} (k: {sum(r[0] == 'k' for r in up['dual'])}, x: {sum(r[0] == 'x' for r in up['dual'])}), all w >= 0")
    ub, M, delta = dual_bound(A, b, w, d)
    print("   M = w.b =", show(M), " delta =", mp.nstr(mp.mpf(delta.numerator) / delta.denominator, 5), " delta < 1e-40:", delta < Fr(1, 10 ** 40))
    print("   upper bound M/(1+delta) =", show(ub), "; ceil to 21 decimals:", math.ceil(ub * 10 ** 21), "e-21")
    print("   width upper - lower =", mp.nstr(mp.mpf((ub - bnd).numerator) / (ub - bnd).denominator, 6), " lower <= upper:", bnd <= ub)
    print("   basis identity exact at u = 1/3 and 7/2 for j = 0..80:", basis_identity_check(d, Fr(1, 3)) and basis_identity_check(d, Fr(7, 2)))
    # numerical check of h closed form for one basis element
    print("== controls on the dual certificate")
    i = max(range(len(w)), key=lambda q: w[q])
    w2 = list(w); w2[i] = w2[i] * (1 + Fr(1, 10 ** 9))
    ub2, M2, d2 = dual_bound(A, b, w2, d)
    print(f"   largest weight (row {i}, {up['dual'][i][0]}) *(1+1e-9): delta = {float(d2):.6g}, bound = {show(ub2, 12)}")
    w3 = w[:-1] + [Fr(0)]
    ub3, M3, d3 = dual_bound(A, b, w3, d)
    print(f"   last weight set to 0: delta = {float(d3):.6g}, bound = {show(ub3, 12)}")
    # wrong row scaling (k rows -p instead of -6p) must spoil the residual
    A4 = [[x / 6 for x in r] if up["dual"][q][0] == "k" else r for q, r in enumerate(A)]
    ub4, M4, d4 = dual_bound(A4, b, w, d)
    print(f"   k rows scaled by 1/6: delta = {float(d4):.6g}, bound = {show(ub4, 12)}")
