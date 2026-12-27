"""Independent HCP lattice sums for V(r)=r^-12-2r^-6 (each pair once).

Ideal ABAB stacking of triangular layers: in-plane edge a=1, layer spacing g.
Z_p(g) = sum_{x != 0} |x|^-p ; optimal scale a^6 = Z12/Z6 ; e_min(g) = -Z6^2/(2 Z12).
Part 1: numeric optimum (e_HCP, g*, d_HCP).
Part 2: bound sup_g Z6^2/Z12 < T by monotone bracketing (Z_p decreasing in g),
        explicit cell-based tail bounds, a small-g column bound and a large-g bound.
Floating point with an a-priori error enclosure, not interval arithmetic.  Every quantity on the
certification path (Part 2) uses float64 IEEE +,-,*,/,sqrt only: integer powers are explicit
products (ipow), no float ** / libm pow.  (Part 1 uses ** (1/6) but is numeric only.)  With u = 2^-53:
 - each squared distance r2 is within 13u (relative) of the true lattice value for the given float g
   (x exact; y from fl(sqrt 3) within 5u; q within 12u; + (m g)^2 within 13u);
 - each term 1/r2^3, 1/r2^6, 1/q^2.5 is then within TAU = 200u of its true value;
 - a float sum of n positive terms in any order (numpy pairwise, then accumulation over layers)
   has relative error <= TAU + 1.01 (n-1) u (1+TAU);  we use EPS(n) = 1.02 (n + 100) u + TAU;
 - points whose computed r2 is on the wrong side of R^2 are handled by taking the upper tail
   beyond R(1-DEL) and the lower tail beyond R(1+DEL), DEL = 1e-12 >> 13u;
 - the few flops in tail formulas and in ratios are covered by the factors 1 +- SAFE, SAFE = 1e-13.
Printed bounds are rounded outward (ceiling for upper bounds, floor for lower bounds).
"""
import math, sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import numpy as np

U = 2.0 ** -53
TAU = 200 * U
DEL = 1e-12
SAFE = 1e-13
S3 = math.sqrt(3.0)


def eps(n):
    return 1.02 * (n + 100) * U + TAU


def up(x, nd):
    return str(Decimal(x).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_CEILING))


def dn(x, nd):
    return str(Decimal(x).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_FLOOR))


def ipow(x, k):
    """x^k for integer k by repeated multiplication (and one division if k < 0); |k|+1 roundings"""
    r = 1.0
    for _ in range(abs(k)):
        r = r * x
    return 1.0 / r if k < 0 else r


def inv_pow(r2, p):
    """r2^(-p/2) for p in (5, 6, 12) with basic IEEE operations only"""
    t = 1.0 / r2
    t3 = t * t * t
    if p == 6:
        return t3
    if p == 12:
        return t3 * t3
    return t * t / np.sqrt(r2)          # p == 5


def inplane(R, off):
    """squared in-plane norms (sorted) of triangular lattice points + off, norm <= R"""
    n = int(R / (S3 / 2)) + 3
    i, j = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1), indexing="ij")
    x = i + 0.5 * j + off[0]
    y = (S3 / 2) * j + off[1]
    q = (x * x + y * y).ravel()
    q = q[q <= R * R + 1e-9]
    return np.sort(q)


class HCP:
    def __init__(self, R):
        self.R = R
        self.qA = inplane(R, (0.0, 0.0))
        self.qA = self.qA[self.qA > 1e-12]          # origin removed only in layer 0
        self.qA0 = inplane(R, (0.0, 0.0))
        self.qB = inplane(R, (0.5, 0.5 / S3))

    def partial(self, g, ps=(6, 12)):
        R = self.R
        out = {p: 0.0 for p in ps}
        nterms = 0
        nmax = int(R / g) + 2
        for m in range(-nmax, nmax + 1):
            z = m * g
            z2 = z * z
            if z2 > R * R:
                continue
            if m % 2 == 0:
                q = self.qA if m == 0 else self.qA0
            else:
                q = self.qB
            k = np.searchsorted(q, R * R - z2, side="right")
            if k == 0:
                continue
            r2 = q[:k] + z2
            nterms += k
            for p in ps:
                out[p] += float(np.sum(inv_pow(r2, p)))
        return out, nterms

    def tails(self, g, p):
        """upper/lower bounds of sum over |x|>R, both sublattices"""
        R = self.R
        v = S3 * g                      # cell volume of the Bravais lattice (2 atoms per 2v)
        rc = 0.5 * math.sqrt(3 + 4 * g * g)
        assert R - 2 * rc > 0
        u = R * (1 - DEL) - 2 * rc
        up = 4 * math.pi / v * (ipow(u, 3 - p) / (p - 3) + 2 * rc * ipow(u, 2 - p) / (p - 2) + rc * rc * ipow(u, 1 - p) / (p - 1))
        U = R * (1 + DEL) + 2 * rc
        lo = 4 * math.pi / v * (ipow(U, 3 - p) / (p - 3) - 2 * rc * ipow(U, 2 - p) / (p - 2) + rc * rc * ipow(U, 1 - p) / (p - 1))
        return 2 * up * (1 + SAFE), 2 * lo * (1 - SAFE)          # two sublattices

    def bounds(self, g):
        s, n = self.partial(g)
        E = eps(n)
        u6, l6 = self.tails(g, 6)
        u12, l12 = self.tails(g, 12)
        Z6u = (s[6] * (1 + E) + u6) * (1 + SAFE)
        Z12l = (s[12] * (1 - E) + l12) * (1 - SAFE)
        Z6m = s[6] + 0.5 * (u6 + l6)
        Z12m = s[12] + 0.5 * (u12 + l12)
        return Z6u, Z12l, Z6m, Z12m


def sums2d(R=400.0):
    """upper bounds of S_p = sum over A\\0 and B in-plane columns of rho^-p, p=5,6"""
    qA = inplane(R, (0, 0)); qA = qA[qA > 1e-12]
    qB = inplane(R, (0.5, 0.5 / S3))
    out = {}
    A0 = S3 / 2; rc = S3 / 2; u = R - 2 * rc
    E = eps(len(qA) + len(qB))
    for p in (5, 6):
        part = float(np.sum(inv_pow(qA, p)) + np.sum(inv_pow(qB, p)))
        tail = 2 * 2 * math.pi / A0 * (ipow(u, 2 - p) / (p - 2) + rc * ipow(u, 1 - p) / (p - 1))
        out[p] = (part * (1 + E) + tail * (1 + SAFE)) * (1 + SAFE)
    return out


def main():
    T = float(sys.argv[1]) if len(sys.argv) > 1 else 2 * 8.6112379
    H = HCP(float(sys.argv[2]) if len(sys.argv) > 2 else 60.0)
    # ---- numeric optimum
    from scipy.optimize import minimize_scalar
    Hn = HCP(100.0)
    f = lambda g: -(lambda b: b[2] ** 2 / b[3])(Hn.bounds(g))
    res = minimize_scalar(f, bounds=(0.80, 0.83), method="bounded", options={"xatol": 1e-9})
    g = res.x
    b = Hn.bounds(g)
    Rm = b[2] ** 2 / b[3]
    a = (b[3] / b[2]) ** (1 / 6)
    nn = a * min(1.0, math.sqrt(1 / 3 + g * g))
    print(f"numeric optimum: g*={g:.9f} c/a={2*g:.9f} e_HCP~{-Rm/2:.10f} a*={a:.9f} d_HCP={nn:.9f}")
    print(f"  ideal c/a = {math.sqrt(8/3):.9f}; Z6={b[2]:.10f} Z12={b[3]:.10f}")
    # ---- small g: column bound for g in (0, 0.2]
    S = sums2d()
    z6, z12 = 1.0173430619844491, 1.0002460865533080   # zeta(6), zeta(12)
    gs = 0.2
    col = 2 * z6 + 64 * ipow(gs, 6) * S[6] + 12 * math.pi * ipow(gs, 5) * S[5]
    smallg = col * col / (2 * z12) * (1 + SAFE)
    print(f"small g (0,{gs}]: sup R <= {up(smallg, 4)}  (S5<={up(S[5], 4)}, S6<={up(S[6], 4)})")
    assert smallg < T
    # ---- large g: g >= 3
    G = 3.0
    bG = H.bounds(G)
    qA = H.qA
    Z12plane = float(np.sum(inv_pow(qA, 12))) * (1 - eps(len(qA))) * (1 - SAFE)
    largeg = bG[0] * bG[0] / Z12plane * (1 + SAFE)
    print(f"large g [{G},inf): sup R <= {up(largeg, 4)}")
    assert largeg < T
    # ---- bracketing on [0.2, 3]
    cache = {}

    def B(x):
        if x not in cache:
            cache[x] = H.bounds(x)[:2]
        return cache[x]

    stack = [(0.2, 3.0)]
    worst = -1.0; n = 0; minw = 1.0
    while stack:
        lo, hi = stack.pop()
        z6u = B(lo)[0]
        ub = z6u * z6u / B(hi)[1] * (1 + SAFE)
        if ub < T:
            n += 1
            if ub > worst:
                worst, wint = ub, (lo, hi)
            minw = min(minw, hi - lo)
            continue
        if hi - lo < 1e-9:
            print("FAILED to certify near", lo, hi, ub); return
        mid = 0.5 * (lo + hi)
        stack += [(lo, mid), (mid, hi)]
    print(f"[0.2,3]: {n} intervals certified, {len(cache)} evaluations, smallest width {minw:.2e}")
    allw = max(worst, smallg, largeg)
    print(f"  max bracket bound R <= {up(worst, 9)} on {wint}")
    print(f"all g: sup R <= {up(allw, 9)} < T = {T}; => e_HCP >= {dn(-allw / 2, 9)}")


if __name__ == "__main__":
    main()
