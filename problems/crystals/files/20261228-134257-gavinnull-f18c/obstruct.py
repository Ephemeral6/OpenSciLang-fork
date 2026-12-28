"""Obstruction map for Theil / Flatley-Theil / Goel style crystallization proofs
applied to V(r) = r^-12 - 2 r^-6 and to the family Phi_s(r) = r^-2s - 2 r^-s.

Usage:  python3 obstruct.py cert      # certified checks for s = 6 (mpmath interval arithmetic)
        python3 obstruct.py scan      # numerical scan over s (floating point, not a proof)

Only numpy and mpmath are needed.  All lattice sums are exact integer shell counts
(numpy integer arithmetic) plus a rigorous two-sided tail enclosure.
"""
import sys
from fractions import Fraction as Fr
import numpy as np
import mpmath
from mpmath import iv, mpf

iv.dps = 40
mpmath.mp.dps = 30

# ---------------------------------------------------------------- lattices
def counts_fcc(R):
    """FCC with nearest-neighbour distance 1: x = (i,j,k)/sqrt2, i+j+k even.
    Returns {n: count} with |x|^2 = n/2, 0 < |x| <= R."""
    m = int(np.floor(R * np.sqrt(2))) + 1
    r = np.arange(-m, m + 1, dtype=np.int64)
    out = {}
    for i in r:
        J, K = np.meshgrid(r, r, indexing="ij")
        n = i * i + J * J + K * K
        ok = ((i + J + K) % 2 == 0) & (n > 0) & (n <= 2 * R * R)
        vals, cnt = np.unique(n[ok], return_counts=True)
        for a, b in zip(vals.tolist(), cnt.tolist()):
            out[a] = out.get(a, 0) + b
    return out, 2


def counts_hcp(R):
    """Ideal HCP (c/a = sqrt(8/3)) with nearest-neighbour distance 1, seen from an A site.
    A sites: i a1 + j a2 + k c, |.|^2 = i^2+ij+j^2 + 8k^2/3.
    B sites: + (a1+a2)/3 + c/2,  |.|^2 = i^2+ij+j^2+i+j+1/3 + 2(2k+1)^2/3.
    Returns {n: count} with |x|^2 = n/3."""
    m = int(np.ceil(1.2 * R)) + 2      # i^2+ij+j^2 >= (3/4) max(|i|,|j|)^2
    r = np.arange(-m, m + 1, dtype=np.int64)
    I, J = np.meshgrid(r, r, indexing="ij")
    pa =3 * (I * I + I * J + J * J)
    pb = 3 * (I * I + I * J + J * J + I + J) + 1
    kmax = int(np.ceil(R / np.sqrt(8.0 / 3.0))) + 2
    out = {}
    def add(arr):
        ok = (arr > 0) & (arr <= 3 * R * R)
        vals, cnt = np.unique(arr[ok], return_counts=True)
        for a, b in zip(vals.tolist(), cnt.tolist()):
            out[a] = out.get(a, 0) + b
    for k in range(-kmax, kmax + 1):
        add(pa + 8 * k * k)
        add(pb + 2 * (2 * k + 1) ** 2)
    return out, 3


def counts_tri(R):
    """Triangular lattice, nearest-neighbour distance 1: |x|^2 = i^2+ij+j^2."""
    m = int(np.ceil(2 * R)) + 2
    r = np.arange(-m, m + 1, dtype=np.int64)
    I, J = np.meshgrid(r, r, indexing="ij")
    n = I * I + I * J + J * J
    ok = (n > 0) & (n <= R * R)
    vals, cnt = np.unique(n[ok], return_counts=True)
    return dict(zip(vals.tolist(), cnt.tolist())), 1


GEOM = {  # dimension, volume per point, safe cell radius (>= covering radius)
    "fcc": (3, 1 / np.sqrt(2)), "hcp": (3, 1 / np.sqrt(2)), "tri": (2, np.sqrt(3) / 2),
}


def tail(kind, R, p):
    """Interval enclosing sum_{|x|>R} |x|^-p by comparing each point with the average over its
    Voronoi cell (volume v per point); every cell lies in a ball of radius c >= covering radius
    (1/sqrt2 for FCC and ideal HCP, 1/sqrt3 for the triangular lattice, all at unit NN)."""
    d, _ = GEOM[kind]
    v = iv.sqrt(2) / 2 if kind != "tri" else iv.sqrt(3) / 2
    w = 4 * iv.pi if d == 3 else 2 * iv.pi
    c = iv.mpf("0.7072") if d == 3 else iv.mpf("0.5774")
    R = iv.mpf(R)
    L = R - 2 * c          # upper: int_{L}^inf (t+c)^{d-1} t^-p dt
    Lp = R + 2 * c         # lower: int_{L'}^inf (t-c)^{d-1} t^-p dt >= ...
    if d == 3:
        hi = L ** (3 - p) / (p - 3) + 2 * c * L ** (2 - p) / (p - 2) + c * c * L ** (1 - p) / (p - 1)
        lo = Lp ** (3 - p) / (p - 3) - 2 * c * Lp ** (2 - p) / (p - 2)
    else:
        hi = L ** (2 - p) / (p - 2) + c * L ** (1 - p) / (p - 1)
        lo = Lp ** (2 - p) / (p - 2) - c * Lp ** (1 - p) / (p - 1)
    lo = lo * w / v
    hi = hi * w / v
    return iv.mpf([max(mpf(0), lo.a), hi.b])


class Lattice:
    def __init__(self, kind, R):
        self.kind, self.R = kind, R
        f = {"fcc": counts_fcc, "hcp": counts_hcp, "tri": counts_tri}[kind]
        self.cnt, self.den = f(R)
        self.keys = sorted(self.cnt)

    def S(self, p, ivmode=True):
        """sum over x != 0 of |x|^-p, as an interval (ivmode) or a float."""
        if ivmode:
            tot = iv.mpf(0)
            for n in self.keys:
                tot += self.cnt[n] * (iv.mpf(n) / self.den) ** (-iv.mpf(p) / 2)
            return tot + tail(self.kind, self.R, p)
        n = np.array(self.keys, dtype=float)
        c = np.array([self.cnt[k] for k in self.keys], dtype=float)
        t = tail(self.kind, self.R, p)
        return float(np.sum(c * (n / self.den) ** (-p / 2.0))) + float(t.mid)

    def shells(self, upto):
        return [(n, self.den, self.cnt[n]) for n in self.keys if n / self.den <= upto + 1e-12]


# ---------------------------------------------------------------- potentials
def Phi(r, s, M=iv):
    return r ** (-2 * s) - 2 * r ** (-s)


def Phi2(r, s, M=iv):
    """second derivative of r^-2s - 2 r^-s"""
    return 2 * s * (2 * s + 1) * r ** (-2 * s - 2) - 2 * s * (s + 1) * r ** (-s - 2)


def goel_u(s, M=iv):
    """Goel's zero-pressure common-stress gauge (eq. (3.1) with P = 0, b = 2):
    u = b a^{(b-1)s} = 2 (2 + R^-2s) / (2 + R^-s), R = sqrt 2.  W(t) = t^-2s - u t^-s."""
    two = M.mpf(2)
    return 2 * (2 + two ** (-M.mpf(s))) / (2 + two ** (-M.mpf(s) / 2))


def W(t, s, u):
    return t ** (-2 * s) - u * t ** (-s)


def _dec(x, k, up):
    """x (mpf) rounded to about k significant decimal digits, downward (up=False) or upward,
    computed exactly from the binary value, so printed bounds stay one-sided."""
    x = mpf(x)
    if not mpmath.isfinite(x):
        return mpmath.nstr(x, k)
    m, e = x.man_exp
    f = abs(Fr(int(m)) * Fr(2) ** int(e))
    if x < 0:
        f = -f
    if f == 0:
        return "0"
    d = k - 1 - int(mpmath.floor(mpmath.log10(abs(x))))
    q = Fr(10) ** d
    n = -((-f * q).__floor__()) if up else (f * q).__floor__()
    if d <= 0:
        return str(n * 10 ** (-d))
    sg, n = ("-" if n < 0 else ""), abs(n)
    return "%s%d.%0*d" % (sg, n // 10 ** d, d, n % 10 ** d)


def dn(x, k=6):
    return _dec(x, k, False)


def up(x, k=6):
    return _dec(x, k, True)


def loc(x, k=6):
    """approximate location (not a bound)"""
    return mpmath.nstr(mpf(x.a) if hasattr(x, "a") else x, k)


def fmt(x, k=6):
    """intervals are printed with outward rounding: [lower rounded down, upper rounded up]"""
    if hasattr(x, "a"):
        return "[%s, %s]" % (dn(x.a, k + 2), up(x.b, k + 2))
    return mpmath.nstr(x, k)


# ---------------------------------------------------------------- certified part (s = 6)
def cert():
    s = 6
    print("=== certified checks, V(r) = r^-12 - 2 r^-6 (mpmath iv, %d digits) ===" % iv.dps)
    R3, R2 = 60, 150
    fcc, hcp, tri = Lattice("fcc", R3), Lattice("hcp", R3), Lattice("tri", R2)
    print("shell counts (unit NN):")
    print("  FCC first shells (|x|^2, count):", [(Fr(n, d), c) for n, d, c in fcc.shells(4.01)])
    print("  HCP first shells (|x|^2, count):", [(Fr(n, d), c) for n, d, c in hcp.shells(4.01)])
    print("  TRI first shells (|x|^2, count):", [(Fr(n, d), c) for n, d, c in tri.shells(4.01)])
    print("  points enumerated: FCC %d, HCP %d (R=%d), TRI %d (R=%d)" % (
        sum(fcc.cnt.values()), sum(hcp.cnt.values()), R3, sum(tri.cnt.values()), R2))

    # --- FCC normalisation used by Flatley-Theil (eq. (vnorm)), and controls
    F12, F6 = fcc.S(12), fcc.S(6)
    H12, H6 = hcp.S(12), hcp.S(6)
    lamF = (F12 / F6) ** (iv.mpf(1) / 6)
    eF = -(F6 ** 2) / (2 * F12)      # min_r (1/2)(r^-12 F12 - 2 r^-6 F6)
    eH_ideal = -(H6 ** 2) / (2 * H12)
    print("\n[control] FCC sums S12, S6 =", fmt(F12, 10), fmt(F6, 10))
    print("[control] FCC optimum: NN =", fmt(lamF, 8), " energy/atom =", fmt(eF, 9), "(literature -8.610200)")
    print("[control] ideal-c/a HCP optimum energy/atom =", fmt(eH_ideal, 9), "(relaxed HCP -8.611070)")
    VlF = Phi(lamF, s)
    def Vt(r):   # Flatley-Theil normalised potential  V(lam r)/|V(lam)|
        return Phi(lamF * r, s) / (-VlF)
    def Vt2(r):
        return Phi2(lamF * r, s) * lamF ** 2 / (-VlF)
    print("[FT] |V(lam_F)| =", fmt(-VlF, 8))

    # (vone) & (vtwo) incompatibility.  Vt'' < 0 for lam r > (13/7)^(1/6);  Vt'' decreasing for lam r < (13/4)^(1/6).
    # alpha2 := largest alpha with Vt''(1+alpha) >= 1 (bisection, then certified bracket)
    def f2(a):
        return Vt2(1 + iv.mpf(a)) - 1
    lo, hi = mpf("0.05"), mpf("0.3")
    for _ in range(60):
        mid = (lo + hi) / 2
        if f2(mid).b < 0:      # certified Vt''(1+mid) < 1
            hi = mid
        else:
            lo = mid
    a2 = hi
    print("[FT vtwo] certified Vt''(1+a2) < 1 at a2 <=", up(a2, 8), ": Vt''(1+a2) =", fmt(Vt2(1 + iv.mpf(a2))),
          "; hence (vtwo) fails for every alpha >= a2")
    # (vone): alpha * Vt(1-alpha) >= 1.  The product is increasing in alpha where Vt(1-alpha)>0.
    g = iv.mpf(a2) * Vt(1 - iv.mpf(a2))
    print("[FT vone] at a = a2: a*Vt(1-a) =", fmt(g), " (needs >= 1)  ->", "INCOMPATIBLE" if g.b < 1 else "??")
    def f1(a):
        return iv.mpf(a) * Vt(1 - iv.mpf(a)) - 1
    lo, hi = mpf("0.1"), mpf("0.4")
    for _ in range(80):
        mid = (lo + hi) / 2
        if f1(mid).b < 0:
            lo = mid
        else:
            hi = mid
    print("[FT vone] (vone) fails for every alpha <= a1, a1 >=", dn(lo, 8), "; physical hard-core radius (1-a1)*lam_F =", fmt((1 - iv.mpf(lo)) * lamF))
    # monotonicity facts used (certified): Vt'' decreasing on (0, (13/4)^(1/6)/lam): V''' = -2184 r^-15 + 672 r^-9 < 0 iff r^6 < 13/4
    print("   inflection of V: r = (13/7)^(1/6) =", fmt((iv.mpf(13) / 7) ** (iv.mpf(1) / 6)),
          "; V'' minimum at r = (13/4)^(1/6) =", fmt((iv.mpf(13) / 4) ** (iv.mpf(1) / 6)))
    rm = (iv.mpf(13) / 4) ** (iv.mpf(1) / 6) / lamF
    print("[FT (2.7)] |Vt''| at r_m = (13/4)^(1/6)/lam_F =", fmt(rm), ":", fmt(abs(Vt2(rm))),
          "; condition needs <= alpha^(1/4) < 1 for alpha < 1 -> FAILS for every alpha with 1+alpha <= r_m")
    print("   r_m - 1 =", fmt(rm - 1), "> a2, so every alpha allowed by (vtwo) has r_m in [1+alpha, sqrt(7/2)]")
    # (vfive): |V''(r)| <= alpha r^-10 on r >= sqrt(7/2): r^10 |Vt''(r)| ~ const * r^2 -> infinity
    for r in [2, 10, 100, 1000]:
        r = iv.mpf(r)
        print("[FT (2.8)] r = %5s: r^10 |Vt''(r)| =" % mpmath.nstr(r.a, 4), fmt(r ** 10 * abs(Vt2(r)), 6))
    # (fcccond)
    T, S3 = iv.sqrt(iv.mpf(8) / 3), iv.sqrt(iv.mpf(3))
    fc = Vt(T) - 3 * Vt(S3)
    print("[FT (2.3)] Vt(sqrt(8/3)) - 3 Vt(sqrt3) =", fmt(fc), " (holds iff alpha <= this^2 =", fmt(fc ** 2), ")")
    print("[FT (2.6)] V'(sqrt3) > 0 :", (12 * ((lamF * S3) ** (-7) - (lamF * S3) ** (-13))).a > 0)

    # --- Theil 2006 (2D), as restated by Betermin-De Luca-Petrache, energy scale c > 0 free
    T12, T6 = tri.S(12), tri.S(6)
    lamT = (T12 / T6) ** (iv.mpf(1) / 6)
    print("\n[control] triangular-lattice optimum NN =", fmt(lamT, 8), " energy/atom =", fmt(-(T6 ** 2) / (2 * T12), 9))
    r0 = iv.mpf(2) ** (-iv.mpf(1) / 6)               # zero of V
    rinf = (iv.mpf(13) / 7) ** (iv.mpf(1) / 6)        # inflection of V
    alo = 1 - r0 / lamT    # (iii) impossible below (V(lam(1-a)) <= 0)
    ahi = rinf / lamT - 1  # (i) impossible above   (V''(lam(1+a)) <= 0)
    print("[Theil] window where (i) and (iii) are not trivially violated: alpha in", fmt(alo), "..", fmt(ahi))
    rq = iv.mpf(4) / 3
    # (iv) for the rescaled potential c V(lam r): its second derivative is c lam^2 V''(lam r).
    # With x = lam r > lam*4/3 > inflection, r^7 |V''(x)| = lam^-7 (84/x - 156/x^7), maximal at x^6 = 13.
    rx = iv.mpf(13) ** (iv.mpf(1) / 6) / lamT
    cand = [rq, iv.mpf("1.4"), iv.mpf("1.5"), rx]
    s7 = max(mpf((r ** 7 * abs(Phi2(lamT * r, s)) * lamT ** 2).a) for r in cand)
    print("[Theil iv] sup_{r>4/3} r^7 lam_T^2 |V''(lam_T r)| >=", dn(s7, 10),
          "(max over r in {4/3, 1.4, 1.5, 13^(1/6)/lam_T}; the last is the maximiser)")
    # Interval sweep over alpha in [alo, ahi].  For alpha in [p, q] any admissible scale c must satisfy
    #   (i)   c >= 1/(lam^2 V''(lam(1+alpha))) >= 1/(lam^2 V''(lam(1+p)))   [V'' decreasing for lam r < (13/4)^(1/6)]
    #   (iii) c >= 1/(alpha V(lam(1-alpha)))  >= 1/(q V(lam(1-q)))           [alpha V(lam(1-alpha)) increasing]
    #   (ii)  c <= alpha / max_{[1+alpha,4/3]}(-V(lam r)) <= q / (-V(lam(1+q)))   [1+q lies in every such range]
    #   (iv)  c <= alpha / sup_{r>4/3} r^7 lam^2 |V''(lam r)| <= q / s7
    worst = None
    N = 4000
    a0, a1 = alo.a, ahi.b
    ratio_min = None
    ratio3_min = None
    for k in range(N):
        p = a0 + (a1 - a0) * k / N
        q = a0 + (a1 - a0) * (k + 1) / N
        P, Q = iv.mpf(p), iv.mpf(q)
        E = lambda x, end: mpf(getattr(x, end))      # endpoint as an exact mpf
        v2p = E(Phi2(lamT * (1 + P), s) * lamT ** 2, "b")
        Lc_i = E(1 / iv.mpf(v2p), "a") if v2p > 0 else mpf("inf")
        vq = E(Phi(lamT * (1 - Q), s), "b")
        Lc_iii = E(1 / (iv.mpf(q) * vq), "a") if vq > 0 else mpf("inf")
        Lc = max(Lc_i, Lc_iii)
        mV = E(-Phi(lamT * (1 + Q), s), "a")
        Uc_ii = E(iv.mpf(q) / mV, "b") if mV > 0 else mpf("inf")
        Uc_iv = E(iv.mpf(q) / s7, "b")
        Uc = min(Uc_ii, Uc_iv)
        ratio = E(iv.mpf(Lc) / Uc, "a") if Lc != mpf("inf") else mpf("inf")
        r3 = E(iv.mpf(Lc) / Uc_ii, "a") if Lc != mpf("inf") else mpf("inf")
        if ratio3_min is None or r3 < ratio3_min[0]:
            ratio3_min = (r3, p, q)
        if ratio_min is None or ratio < ratio_min[0]:
            ratio_min = (ratio, p, q, Lc_i, Lc_iii, Uc_ii, Uc_iv)
        if not ratio > 1:
            worst = (p, q)
            break
    if worst is None:
        rm_, p, q, Lci, Lciii, Ucii, Uciv = ratio_min
        print("[Theil] certified: for every alpha in the window, max(lower c) / min(upper c) > 1;"
              " smallest certified ratio >= %s on alpha in [%s, %s]" % (dn(rm_), loc(p), loc(q)))
        print("        there: c >= %s (i), %s (iii);  c <= %s (ii), %s (iv)" % (dn(Lci), dn(Lciii), up(Ucii), up(Uciv)))
        r3m, p3, q3 = ratio3_min
        print("        dropping (iv): smallest certified ratio max((i),(iii)) / (ii) >= %s on alpha in [%s, %s]"
              % (dn(r3m), loc(p3), loc(q3)))
    else:
        print("[Theil] sweep could not certify infeasibility near alpha in", worst)

    # --- Goel, b = 2, s = 6, zero pressure
    print("\n[Goel gauge] a^6 = 129/136 exactly; u = 129/68; a =", fmt((iv.mpf(129) / 136) ** (iv.mpf(1) / 6), 8))
    u = Fr(129, 68)
    Wf = lambda t: t ** -12 - u * t ** -6
    tz = (iv.mpf(68) / 129) ** (iv.mpf(1) / 6)
    print("[Goel pruning] W(t) > 0 iff t < (68/129)^(1/6) =", fmt(tz, 8), "(normalised);",
          " physical", fmt(tz * (iv.mpf(129) / 136) ** (iv.mpf(1) / 6), 8))
    eta_min = 1 / tz - 1
    print("   H_s > 0 on (0, t0] with t0 = 1/(1+eta) needs eta >", fmt(eta_min, 6),
          "; then (1+delta)/(1+eta) > 1+delta/2 needs delta > 2 eta/(1-eta) =", fmt(2 * eta_min / (1 - eta_min), 6))
    t0 = Fr(21, 22)
    print("   with delta < 1/10 (contacts = distances < 1.1): eta < 1/21, t0 > 21/22; W(21/22) =",
          float(Wf(t0)), "(exact rational:", Wf(t0) < 0, "< 0); physical r =", fmt(iv.mpf(21) / 22 * (iv.mpf(129) / 136) ** (iv.mpf(1) / 6), 6))
    W1 = Wf(Fr(1))
    Winf = -(u / 2) ** 2
    print("[Goel exceptional] W(1) =", W1, "=", float(W1), "; inf W = -(u/2)^2 =", float(Winf),
          "; present-contact loss W(1)-inf W =", float(W1 - Winf))
    WR = Fr(1, 64) - u / 8
    print("   3 W(sqrt2) =", 3 * WR, "=", float(3 * WR), "; ratio to one missing contact |W(1)|:", float(-3 * WR / -W1))
    W2_1 = 156 - u * 42
    print("[Goel stiffness] W''(1) =", float(W2_1), ">= b(b-1)s^2 = 72 :", W2_1 >= 72)
    # stacking hierarchy: e_H - e_F = W(T) + O(A(sqrt3)+B^2)
    Tq, S3q = Fr(8, 3), Fr(3)
    WT = Fr(27, 512) ** 2 - u * Fr(27, 512)          # T^-12 = (3/8)^6, T^-6 = (3/8)^3
    W3 = Fr(1, 729) - u * Fr(1, 27)
    print("[Goel stacking] W(T) =", float(WT), "; FCC-extra sqrt3 shell, (1/2)(24-18) W(sqrt3) = 3 W(sqrt3) =", float(3 * W3),
          "; ratio 3W(sqrt3)/W(T) =", float(3 * W3 / WT), "(exact rational, >1:", 3 * W3 / WT > 1, ")")
    dHF = (hcp.S(12) - fcc.S(12) - iv.mpf(129) / 68 * (hcp.S(6) - fcc.S(6))) / 2
    print("   unrelaxed e_H - e_F (unit NN, normalised) =", fmt(dHF, 6), "; kappa = (e_H-e_F)/W(T) =",
          fmt(dHF / (iv.mpf(WT.numerator) / WT.denominator), 6), " (Goel's asymptotics need kappa -> 1)")
    A = lambda r2: r2 ** -6 + u * r2 ** -3          # A(r) = r^-12 + u r^-6, argument r^2
    print("   A(sqrt3)/A(T) =", float(A(S3q) / A(Tq)), "; B = A(T) =", float(A(Tq)), "; B^2 =", float(A(Tq) ** 2))
    # partial sums of e_H - e_F over shells: show the alternating cancellation
    print("   shell-by-shell (1/2) sum (c_H - c_F) W(r), cumulative:")
    dic = {}
    for n, d, c in hcp.shells(400.0 + 1e-9):
        dic[Fr(n, d)] = dic.get(Fr(n, d), 0) + c
    for n, d, c in fcc.shells(400.0 + 1e-9):
        dic[Fr(n, d)] = dic.get(Fr(n, d), 0) - c
    cum = Fr(0)
    marks = [16, 25, 36, 64, 100, 225, 400]
    keys = sorted(k for k in dic if dic[k] != 0)
    flips = []          # (r^2, cumulative) at every sign change of the partial sum
    for idx, r2 in enumerate(keys):
        term = Fr(dic[r2], 2) * (r2 ** -6 - u * r2 ** -3)
        prev, cum = cum, cum + term
        if prev != 0 and (prev > 0) != (cum > 0):
            flips.append((r2, cum))
        if r2 <= 9:
            print("     r^2 = %-6s  c_H - c_F = %+3d  term = %+.6f  cumulative = %+.6f" % (r2, dic[r2], float(term), float(cum)))
        nxt = keys[idx + 1] if idx + 1 < len(keys) else r2 + 10 ** 6
        while marks and r2 <= marks[0] < nxt:
            print("     cumulative over all shells with r <= %-3d : %+.10f (exact rational, printed rounded)" % (round(marks[0] ** 0.5), float(cum)))
            marks.pop(0)
    print("   sign changes of the partial sum for r <= 20: %d in total, %d with r > 3" % (
        len(flips), sum(1 for r2, _ in flips if r2 > 9)))
    print("   sign changes with r > 3 (r^2, partial sum after that shell):")
    for r2, c in flips:
        if r2 > 9:
            print("     r^2 = %-7s r = %.4f  cumulative = %+.10f" % (r2, float(r2) ** 0.5, float(c)))
    print("   last sign change within r <= 20 at r^2 =", flips[-1][0], "(r = %.4f)" % float(flips[-1][0]) ** 0.5)


# ---------------------------------------------------------------- certified, family
def certfamily():
    """For integer s, Phi_s = r^-2s - 2 r^-s, certify with interval arithmetic:
    (FT) no alpha satisfies both (vone) and (vtwo);  (Theil) the window where (i) and (iii) can
    hold at all is empty, or (for small s) the four conditions are incompatible on it.
    Monotonicity used: Phi'' has its only zero at r^s = (2s+1)/(s+1) and Phi''' its only zero at
    r^s = 2(2s+1)/(s+2) > (2s+1)/(s+1); so Phi'' decreases on (0, inflection] and is < 0 beyond."""
    print("=== certified family checks (mpmath iv) ===")
    fcc, tri = Lattice("fcc", 40), Lattice("tri", 150)
    for s in list(range(6, 21)) + [24, 30, 40, 60]:
        S = iv.mpf(s)
        lam = (fcc.S(2 * s) / fcc.S(s)) ** (1 / S)
        dep = -Phi(lam, S)
        Vt = lambda r: Phi(lam * r, S) / dep
        Vt2 = lambda r: Phi2(lam * r, S) * lam ** 2 / dep
        lo, hi = mpf("1e-4"), mpf("0.5")
        for _ in range(60):
            mid = (lo + hi) / 2
            if (Vt2(1 + iv.mpf(mid)) - 1).b < 0:
                hi = mid
            else:
                lo = mid
        a2 = iv.mpf(hi)
        g = a2 * Vt(1 - a2)
        ft = "incompatible" if g.b < 1 else "NOT certified"
        # Theil window
        lamT = (tri.S(2 * s) / tri.S(s)) ** (1 / S)
        r0 = iv.mpf(2) ** (-1 / S)
        rinf = ((2 * S + 1) / (S + 1)) ** (1 / S)
        alo, ahi = 1 - r0 / lamT, rinf / lamT - 1
        if alo.a > ahi.b:
            th = "window empty ((iii) fails for alpha <= %s, (i) fails for alpha >= %s)" % (
                dn(alo.a, 5), up(ahi.b, 5))
        else:
            # sweep as in cert(), (i)-(iii) only
            N, worst, best = 2000, None, mpf("inf")
            a0, a1 = mpf(alo.a), mpf(ahi.b)
            for k in range(N):
                p, q = a0 + (a1 - a0) * k / N, a0 + (a1 - a0) * (k + 1) / N
                v2p = mpf((Phi2(lamT * (1 + iv.mpf(p)), S) * lamT ** 2).b)
                vq = mpf(Phi(lamT * (1 - iv.mpf(q)), S).b)
                mV = mpf((-Phi(lamT * (1 + iv.mpf(q)), S)).a)
                if v2p <= 0 or vq <= 0:
                    continue
                L = max(mpf((1 / iv.mpf(v2p)).a), mpf((1 / (iv.mpf(q) * vq)).a))
                U = mpf((iv.mpf(q) / mV).b)
                r = mpf((iv.mpf(L) / U).a)
                best = min(best, r)
                if not r > 1:
                    worst = (p, q)
                    break
            th = ("(i)-(iii) incompatible, certified ratio >= %s" % dn(best, 4)) if worst is None else "NOT certified"
        print("s=%2d  lam_F in %s  FT: a2<=%s, a2*Vt(1-a2) <= %s -> %s | Theil: %s" % (
            s, fmt(lam, 6), up(a2.b, 5), up(g.b, 5), ft, th), flush=True)


# ---------------------------------------------------------------- numerical scan over s
def theil_ratio(s, tri):
    """Theil (2D) conditions (i)-(iv) with free energy scale c, numerically.
    Returns (min_alpha max(L)/min(U) with all four, same without (iv), smallest alpha with ratio <= 1)."""
    mp = mpmath.mp
    lam = mpf((tri.S(float(2 * s), False) / tri.S(float(s), False)) ** (1 / float(s)))
    r0 = mpf(2) ** (-1 / s)
    rinf = (mpf(2 * s + 1) / (s + 1)) ** (1 / s)          # Phi'' = 0
    alo, ahi = 1 - r0 / lam, rinf / lam - 1
    rr = [mpf(4) / 3 * (1 + k / 100.0) for k in range(800)]
    s7 = max(r ** 7 * abs(Phi2(lam * r, s, mp)) * lam ** 2 for r in rr)   # (c V(lam r))'' = c lam^2 V''
    best, best3, afeas = mpf("inf"), mpf("inf"), mpf("nan")
    N = 400
    for k in range(1, N):
        a = alo + (ahi - alo) * k / N
        v2 = Phi2(lam * (1 + a), s, mp) * lam ** 2
        v = Phi(lam * (1 - a), s, mp)
        mV = -Phi(lam * (1 + a), s, mp) if lam * (1 + a) >= 1 else mpf(1)
        if v2 <= 0 or v <= 0:
            continue
        L = max(1 / v2, 1 / (a * v))
        U3 = a / mV
        U = min(U3, a / s7)
        best, best3 = min(best, L / U), min(best3, L / U3)
        if L / U <= 1 and mp.isnan(afeas):
            afeas = a
    return best, best3, afeas


def scan():
    print("=== numerical scan over s for Phi_s = r^-2s - 2 r^-s (floating point; not a proof) ===")
    R3, R2 = 30, 80
    fcc, hcp, tri = Lattice("fcc", R3), Lattice("hcp", R3), Lattice("tri", R2)
    mp = mpmath.mp
    T2, S32 = mpf(8) / 3, mpf(3)
    rows = []
    dshell = {}
    for n, d, c in hcp.shells(R3 * R3):
        dshell[Fr(n, d)] = dshell.get(Fr(n, d), 0) + c
    for n, d, c in fcc.shells(R3 * R3):
        dshell[Fr(n, d)] = dshell.get(Fr(n, d), 0) - c
    dshell = {k: v for k, v in dshell.items() if v != 0}
    svals = [6, 7, 8, 9, 10, 12, 14, 16, 18, 20, 24, 30, 40, 60]
    for s in svals:
        s = mpf(s)
        u = goel_u(s, mp)
        Wn = lambda t: t ** (-2 * s) - u * t ** (-s)
        tz = u ** (-1 / s)                                   # W > 0 iff t < tz
        g2 = 3 * Wn(mp.sqrt(S32)) / Wn(mp.sqrt(T2))           # sqrt3-term / T-term
        # e_H - e_F from signed shell-count differences (avoids cancelling two nearly equal sums)
        dHF = sum(c * Wn(mp.sqrt(mpf(r2.numerator) / r2.denominator)) for r2, c in dshell.items()) / 2
        kap = dHF / Wn(mp.sqrt(T2))
        g3 = abs(3 * Wn(mp.sqrt(2))) / abs(Wn(1))
        # Flatley-Theil admissibility window (pair conditions only)
        lam = (fcc.S(float(2 * s), False) / fcc.S(float(s), False)) ** (1 / float(s))
        lam = mpf(lam)
        d = -Phi(lam, s, mp)
        Vt = lambda r: Phi(lam * r, s, mp) / d
        Vt2 = lambda r: Phi2(lam * r, s, mp) * lam ** 2 / d
        try:
            a2 = mp.findroot(lambda a: Vt2(1 + a) - 1, (mpf("1e-4"), mpf("0.6")), solver="bisect")
        except Exception:
            a2 = mpf("nan")
        try:
            a1 = mp.findroot(lambda a: a * Vt(1 - a) - 1, (mpf("1e-4"), mpf("0.6")), solver="bisect")
        except Exception:
            a1 = mpf("nan")
        fc = Vt(mp.sqrt(T2)) - 3 * Vt(mp.sqrt(S32))
        a3 = fc ** 2 if fc > 0 else mpf(0)
        # (2.7): need alpha >= (sup_{[1+alpha, sqrt(7/2)]} |Vt''|)^4 ; find smallest alpha satisfying it on a grid
        def sup7(a):
            rr = [1 + a + (mp.sqrt(mpf(7) / 2) - 1 - a) * k / 120 for k in range(121)]
            return max(abs(Vt2(r)) for r in rr)
        grid = [mpf(k) / 500 for k in range(1, 435)]
        a4 = next((a for a in grid if 1 + a < mp.sqrt(mpf(7) / 2) and sup7(a) <= a ** mpf(0.25)), mpf("nan"))
        # (2.8): need alpha >= sup_{r >= sqrt(7/2)} r^10 |Vt''(r)| (infinite if s < 8)
        if s < 8:
            a5 = mpf("inf")
        else:
            rr = [mp.sqrt(mpf(7) / 2) * (1 + k / 50.0) for k in range(2000)]
            a5 = max(r ** 10 * abs(Vt2(r)) for r in rr)
        lo = max(a1, a4, a5)
        hi = min(a2, a3)
        ft = "alpha in [%s, %s]" % (mpmath.nstr(lo, 3), mpmath.nstr(hi, 3)) if lo <= hi else "empty"
        th = theil_ratio(s, tri)
        rows.append((s, tz, g2, kap, g3, a1, a2, a3, a4, a5, ft, th))
        print("s=%4s | Goel: W>0 iff t<%.4f (need >21/22=0.9545) | 3W(sqrt3)/W(T)=%.3f | kappa=%.4f | 3|W(sqrt2)|/|W(1)|=%.3f"
              % (mpmath.nstr(s, 3), tz, g2, kap, g3))
        print("       FT: a1(vone)=%s a2(vtwo)=%s a3(fcc)=%s a4(2.7)=%s a5(2.8)=%s -> %s"
              % tuple([mpmath.nstr(x, 3) for x in (a1, a2, a3, a4, a5)] + [ft]))
        print("       Theil: min over alpha of (needed c)/(allowed c): all four = %s ; (i)-(iii) only = %s ; smallest feasible alpha = %s"
              % tuple(mpmath.nstr(x, 4) for x in th))
    # thresholds by bisection in s (numerical)
    def bis(f, lo, hi):
        flo = f(lo)
        for _ in range(60):
            mid = (lo + hi) / 2
            if (f(mid) > 0) == (flo > 0):
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    sG1 = bis(lambda s: goel_u(s, mp) ** (-1 / s) - mpf(21) / 22, mpf(6), mpf(100))
    def g2f(s):
        u = goel_u(s, mp)
        Wn = lambda t: t ** (-2 * s) - u * t ** (-s)
        return 3 * Wn(mp.sqrt(S32)) / Wn(mp.sqrt(T2)) - 1
    sG2 = bis(g2f, mpf(6), mpf(100))
    print("\ncrossovers in s (b = 2), numerical:")
    print("  Goel pruning positivity  u^(-1/s) > 21/22  (necessary if delta < 1/10) : s > %s" % mpmath.nstr(sG1, 6))
    print("  stacking diagnostic      3W(sqrt3)/W(T) = 1 (crossover, not a necessary condition): s = %s" % mpmath.nstr(sG2, 6))


if __name__ == "__main__":
    {"cert": cert, "scan": scan, "certfamily": certfamily}[sys.argv[1]]()
