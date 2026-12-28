"""Independent exact check of lj-fixed-80 lower.json / upper.json (V(r) = r^-12 - 2 r^-6).

Usage: python chk80.py lower.json upper.json
Lower side: W = e^-k k^2 p(k), H(r) = int e^-k k^4 p(k) sin(rk)/(rk) dk.  For p = sum a_n k^n,
  H(r) = sum a_n (n+3)! Im[(1+ir)^(n+4)] / (r (1+r^2)^(n+4)).
(A) p >= 0 on [0,inf), (B) G(Y) = Y^6 (1+Y)^84 [V(s r) - H(r)] >= 0 on Y = r^2 > 0.
Root counts in exact integers: own Descartes/bisection and sympy continued-fraction isolation (intervals).
Upper side: B_j(k) = sum_i (-1)^(j+i) 2^i C(j,i) k^i/(i+3)!, h(u) = 2 t^3 sum a_j U_{j+1}(x), C = sum (j+2) a_j.
"""
import json, sys, time
from fractions import Fraction as F
from math import comb, factorial, gcd
import sympy as sp

Ysym = sp.Symbol('Y')


def qpoly(coeffs_low_first):  # positive multiple with integer coefficients (same roots, same signs)
    L = 1
    for c in coeffs_low_first:
        L = L * c.denominator // gcd(L, c.denominator)
    return sp.Poly([int(c * L) for c in reversed(coeffs_low_first)], Ysym, domain='ZZ')


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def binom_poly(m):  # (1+Y)^m
    return [F(comb(m, i)) for i in range(m + 1)]


def im_over_r(m):  # Im[(1+ir)^m]/r as polynomial in Y = r^2
    return [F(comb(m, 2 * l + 1) * (-1) ** l) for l in range((m - 1) // 2 + 1)]


def G_poly(p, s):
    d = len(p) - 1
    top = d + 4
    # V(s r) * r^12 (1+Y)^top = (s^-12 - 2 s^-6 Y^3)(1+Y)^top
    G = pmul([F(1) / s ** 12, F(0), F(0), -F(2) / s ** 6], binom_poly(top))
    S = [F(0)]
    for n, a in enumerate(p):
        if a:
            term = pmul(im_over_r(n + 4), binom_poly(top - n - 4))
            S = padd(S, [a * factorial(n + 3) * c for c in term])
    S = [F(0)] * 6 + S
    G = padd(G, [-c for c in S])
    while len(G) > 1 and G[-1] == 0:
        G.pop()
    return G


def var(c):
    s = [x for x in c if x]
    return sum(1 for u, v in zip(s, s[1:]) if (u > 0) != (v > 0))


def taylor1(c):  # coefficients of c(x+1), low first
    c = c[:]
    n = len(c)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            c[j] += c[j + 1]
    return c


def roots01(c, depth=0, stat=None):
    """Number of distinct roots in the open interval (0,1) of integer poly c (low first), by Descartes'
    rule on (1+t)^n c(1/(1+t)) with bisection (Vincent-Collins-Akritas)."""
    stat[0] += 1
    v = var(taylor1(c[::-1]))
    if v == 0:
        return 0
    if v == 1:
        return 1
    if depth > 300:
        raise RuntimeError('depth')
    n = len(c) - 1
    left = [x * 2 ** (n - i) for i, x in enumerate(c)]          # 2^n c(x/2)
    right = taylor1(left)                                        # 2^n c((x+1)/2)
    mid = 1 if right[0] == 0 else 0
    if mid:  # divide out the root at x = 1/2
        right = right[1:]
    return roots01(left, depth + 1, stat) + mid + roots01(right, depth + 1, stat)


def descartes_pos(P):
    c = [int(x) for x in reversed(P.all_coeffs())]
    stat = [0]
    if var(c) == 0:
        return 0, 1
    n = roots01(c, 0, stat) + (1 if sum(c) == 0 else 0) + roots01(c[::-1], 0, stat)  # (0,1), {1}, (1,inf) via x -> 1/x
    return n, stat[0]


def pos_roots(coeffs):
    P = qpoly(coeffs)
    n1, nodes = descartes_pos(P)                                  # own Descartes + bisection, distinct roots in (0,inf)
    n2 = len([iv for iv in P.intervals(inf=0) if iv[0][1] > 0])  # sympy continued-fraction (VAS) isolation
    return n1, n2


def check_lower(p, s, label):
    rp = pos_roots(p)
    G = G_poly(p, s)
    rG = pos_roots(G)
    okA = rp == (0, 0) and p[0] > 0
    okB = rG == (0, 0) and G[0] > 0
    print(f"[{label}] deg p={len(p)-1} roots of p in [0,inf) (own Descartes, sympy VAS)={rp}; deg G={len(G)-1} "
          f"roots of G in [0,inf)={rG}; p(0)={float(p[0]):.6g} G(0)={float(G[0]):.6g} -> A {'ok' if okA else 'FAILS'}, B {'ok' if okB else 'FAILS'}")
    return okA, okB


def dec(x, n=25):
    return sp.N(sp.Rational(x.numerator, x.denominator), n)


def Bcoef(j):
    return [F((-1) ** (j + i) * 2 ** i * comb(j, i), factorial(i + 3)) for i in range(j + 1)]


def U_all(x, m):  # U_0..U_m at x
    U = [F(1), 2 * x]
    while len(U) <= m:
        U.append(2 * x * U[-1] - U[-2])
    return U


def rows(dual, d, s, kscale=-6):
    A, b, w = [], [], []
    Bs = [Bcoef(j) for j in range(d + 1)]
    for kind, val, mult in dual:
        v, m = F(val), F(mult)
        if kind == 'k':
            A.append([kscale * sum(c * v ** i for i, c in enumerate(Bs[j])) for j in range(d + 1)])
            b.append(F(0))
        else:
            assert -1 <= v < 1
            U = U_all(v, d + 1)
            t = (1 + v) / 2
            if v == -1:
                rhs = -1 / s ** 6
            else:
                z = 1 / (s ** 6 * (1 - t) ** 3)
                rhs = z * (t ** 3 * z / 2 - 1)
            A.append([U[j + 1] for j in range(d + 1)])
            b.append(rhs)
        w.append(m)
    return A, b, w


def dual_bound(A, b, w, d):
    D = d + 3
    e = [F(j + 2) + sum(w[r] * A[r][j] for r in range(len(w))) for j in range(d + 1)]
    M = sum(wi * bi for wi, bi in zip(w, b))
    delta = 2 * D ** 6 * sum(abs(x) for x in e)
    return delta, M / (1 + delta), M


def main():
    t0 = time.time()
    lo = json.load(open(sys.argv[1]))
    up = json.load(open(sys.argv[2]))
    s = F(lo['s'])
    p = [F(c) for c in lo['p']]
    d = len(p) - 1
    C = sum(a * factorial(n + 4) for n, a in enumerate(p)) / 2
    print("== lower certificate, s =", s)
    check_lower(p, s, "certificate")
    print("exact lower bound -H(0)/2 =", dec(-C, 30))

    # basis identity check: express p in B_j basis, then C should equal sum (j+2) a_j
    a = [F(0)] * (d + 1)
    rem = p[:]
    for j in range(d, -1, -1):
        Bj = Bcoef(j)
        a[j] = rem[j] / Bj[j]
        for i in range(j + 1):
            rem[i] -= a[j] * Bj[i]
    assert all(x == 0 for x in rem)
    print("C from B-basis sum (j+2) a_j equals C exactly:", sum((j + 2) * aj for j, aj in enumerate(a)) == C)
    # check the h(u) formula against the monomial formula at two rational u
    for u in (F(1, 3), F(7, 2)):
        x = (1 - u * u) / (1 + u * u); t = (1 + x) / 2
        U = U_all(x, d + 1)
        h1 = 2 * t ** 3 * sum(aj * U[j + 1] for j, aj in enumerate(a))
        # monomial formula, exact: sum a_n (n+3)! Im[(1+iu)^(n+4)]/u / (1+u^2)^(n+4)
        h2 = F(0)
        for n, an in enumerate(p):
            im = sum(comb(n + 4, 2 * l + 1) * (-1) ** l * u ** (2 * l) for l in range((n + 3) // 2 + 1))
            h2 += an * factorial(n + 3) * im / (1 + u * u) ** (n + 4)
        print(f"h({u}) via U-basis == via monomials: {h1 == h2}  value {float(h1):.12g}")

    print("== lower controls")
    check_lower([c * (1 + F(1, 10 ** 12)) for c in p], s, "p*(1+1e-12)")
    check_lower([c * (1 - F(1, 10 ** 12)) for c in p], s, "p*(1-1e-12)")
    check_lower(p, s + F(1, 10 ** 9), "s=2+1e-9")
    check_lower([p[0] - F(1, 10 ** 4)] + p[1:], s, "a0-1e-4")

    print("== dual certificate")
    du = up['dual']; sd = F(up['s'])
    assert up['d'] == d and sd == s
    nk = sum(r[0] == 'k' for r in du); nx = sum(r[0] == 'x' for r in du)
    A, b, w = rows(du, d, s)
    print(f"rows {len(w)} (k {nk}, x {nx}); min multiplier >= 0: {min(w) >= 0}; k values >= 0: "
          f"{all(F(r[1]) >= 0 for r in du if r[0]=='k')}; x in [-1,1): {all(-1 <= F(r[1]) < 1 for r in du if r[0]=='x')}")
    delta, ub, M = dual_bound(A, b, w, d)
    print("delta =", sp.N(sp.Rational(delta.numerator, delta.denominator), 6))
    print("upper bound M/(1+delta) =", dec(ub, 30))
    print("width upper - lower =", sp.N(sp.Rational((ub + C).numerator, (ub + C).denominator), 8), " lower<=upper:", -C <= ub)
    print("claimed: -9.131675566769957438060 <= L <= -9.131675566769957437089 ->",
          F('-9.131675566769957438060') <= -C and ub <= F('-9.131675566769957437089'))

    print("== dual controls")
    imax = max(range(len(w)), key=lambda i: w[i])
    w2 = w[:]; w2[imax] *= 1 + F(1, 10 ** 9)
    dl, u2, _ = dual_bound(A, b, w2, d)
    print(f"max multiplier (row {imax+1}, {du[imax][0]}) *(1+1e-9): delta={float(dl):.10g} bound={float(u2):.12g}")
    w3 = w[:]; w3[-1] = F(0)
    dl, u3, _ = dual_bound(A, b, w3, d)
    print(f"last multiplier set to 0: delta={float(dl):.4g} bound={float(u3):.4g}")
    A4, b4, _ = rows(du, d, s, kscale=-1)
    dl, u4, _ = dual_bound(A4, b4, w, d)
    print(f"k rows scaled as -p(k)<=0: delta={float(dl):.4g} bound={float(u4):.4g}")
    print(f"time {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
