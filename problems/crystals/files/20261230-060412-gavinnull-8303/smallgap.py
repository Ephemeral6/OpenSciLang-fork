"""Independent interval check of the small-gap exclusion in X. Bai's two-site proof.

Claim checked (PROOF.md, section "Exclusion of the smaller gaps"): for every
two-site crystal Lambda u (Lambda+t) whose squared distances are all >= 0.72,
written with a reduced plane P = Zu+Zv (a=|u|^2 <= b=|v|^2, m=u.v in [0,a/2])
and steps (p,h), (q,h'), with 0 <= h <= 0.54, h <= h' <= 1.30, b <= 2,
the score  -2E = sum_j w(|x_j|^2)  (w(s) = 2 s^-3 - s^-6, V = r^-12 - 2 r^-6)
is < 17.222, i.e. -E < 8.611.

Method (written for this record; Bai's verify.py was not read or run):
  -2E = C0 + sum over layers (height L, weight wt) of C(z_L, L),
  C(z,L) = sum_{y in P} w(|y - z|^2 + L^2).
Layers: heights nH+h, nH+h' (n>=0, weight 1, cross-sublattice: s >= 0.72) and
nH (n>=1, weight 2, same sublattice: s >= b).  Each layer's shift is
maximised independently (no coupling between layers is used).
  * near layers (L_lo < LCUT): shift square [0,1]^2 restricted to x+y<=1,
    adaptively subdivided; every term bounded by the max of w over its
    squared-distance interval; window of indices plus a Voronoi integral tail.
  * mid layers: C(z,L) <= sum_y 2(|y-z|^2+L^2)^-3 <= sum_y 2(|y|^2+L^2)^-3
    (drop repulsion; the kernel is a positive mixture of Gaussians, so the
    lattice sum is maximal at z=0 by Poisson summation).
  * far layers (nH >= LFAR): Voronoi integral bound summed over n.
Arithmetic: float64 interval arithmetic with outward rounding (np.nextafter
after every correctly rounded IEEE operation); sums get an explicit
gamma_n * sum|x| error bound.  Scalar tail constants get a 1e-9 relative pad.
"""
import math
import sys
import time

import numpy as np

INF = np.inf
SMIN = 0.7199999999          # < 0.72 (weaker separation is safe)
THRESH = 17.2219             # < 17.222
LCUT = 1.6
LFAR = 6.0
KW = 6                       # near-layer window: i,j in [-KW+1, KW]
KM = 12                      # mid-layer / in-plane window: |i|,|j| <= KM
EPS = 2.0 ** -52


def dn(x):
    return np.nextafter(x, -INF)


def up(x):
    return np.nextafter(x, INF)


def sum_up(x, axis=None):
    n = x.shape[axis] if axis is not None else x.size
    s = x.sum(axis=axis)
    err = (n + 2) * EPS * np.abs(x).sum(axis=axis)
    return up(up(s + err))


def wmax(slo, shi):
    """Upper bound of max_{s in [slo,shi]} w(s), w = 2 s^-3 - s^-6, slo > 0."""
    s0 = np.minimum(np.maximum(slo, 1.0), shi)
    s3lo = dn(dn(s0 * s0) * s0)
    s3hi = up(up(s0 * s0) * s0)
    thi = up(1.0 / s3lo)
    tlo = dn(1.0 / s3hi)
    return up(up(2.0 * thi) - dn(tlo * tlo))


def att_up(slo):
    """Upper bound of 2 s^-3 for s >= slo > 0."""
    s3lo = dn(dn(slo * slo) * slo)
    return up(2.0 / s3lo)


def sq_iv(lo, hi):
    l2 = lo * lo
    h2 = hi * hi
    qlo = np.where((lo < 0) & (hi > 0), 0.0, dn(np.minimum(l2, h2)))
    qhi = up(np.maximum(l2, h2))
    return qlo, qhi


def mul_iv(al, ah, bl, bh):
    c = [al * bl, al * bh, ah * bl, ah * bh]
    lo = c[0]
    hi = c[0]
    for t in c[1:]:
        lo = np.minimum(lo, t)
        hi = np.maximum(hi, t)
    return dn(lo), up(hi)


def quad_iv(G, al, ah, bl, bh, L2lo, L2hi):
    """Interval of a*al^2 + b*be^2 + 2 m al be + L^2 (al in [al,ah], be in [bl,bh])."""
    a0, a1, b0, b1, m0, m1 = G
    A2lo, A2hi = sq_iv(al, ah)
    B2lo, B2hi = sq_iv(bl, bh)
    plo, phi = mul_iv(al, ah, bl, bh)
    mplo = dn(np.where(plo < 0, m1 * plo, m0 * plo))
    mphi = up(np.where(phi < 0, m0 * phi, m1 * phi))
    slo = dn(dn(dn(dn(a0 * A2lo) + dn(b0 * B2lo)) + 2.0 * mplo) + L2lo)
    shi = up(up(up(up(a1 * A2hi) + up(b1 * B2hi)) + 2.0 * mphi) + L2hi)
    return slo, shi


def pad(x):
    return x * (1 + 1e-9) + 1e-15


def tail_const(G, K):
    """Upper bound on sum of w over lattice points y with max(|alpha|,|beta|) >= K.

    |alpha u + beta v|^2 >= (A^2/b) max(alpha^2, beta^2); Voronoi cells have
    covering radius c <= sqrt((a+b)/4); sum_{|y-z|>=R} 2|y-z|^-6 <=
    (4 pi / A) [X^-4/4 + c X^-5/5], X = R - 2c.
    """
    a0, a1, b0, b1, m0, m1 = G
    A2 = max(a0 * b0 - m1 * m1, 0.75 * a0 * b0) * (1 - 1e-12)
    R = math.sqrt(A2 / b1) * K * (1 - 1e-12)
    c = math.sqrt((a1 + b1) / 4) * (1 + 1e-12)
    X = R - 2 * c
    assert X > 0.5
    A = math.sqrt(A2) * (1 - 1e-12)
    return pad(4 * math.pi / A * (X ** -4 / 4 + c * X ** -5 / 5))


def far_tail(G, Hlo, N):
    """Upper bound of sum_{n>N} [C(.,nH+h) + C(.,nH+h') + 2 C(.,nH)].

    Per layer C <= (1/A) int F(max(0,|x|-c)) dx, F(t) = 2 (t^2+L^2)^-3, giving
    g(L) = (pi/(A L^4)) [1 + 3 pi c/(4L) + 2c^2/L^2], decreasing in L; then
    sum_{n>N} g(nH+beta) <= (1/H) int_{NH}^inf g.
    """
    a0, a1, b0, b1, m0, m1 = G
    A2 = max(a0 * b0 - m1 * m1, 0.75 * a0 * b0) * (1 - 1e-12)
    A = math.sqrt(A2) * (1 - 1e-12)
    c = math.sqrt((a1 + b1) / 4) * (1 + 1e-12)
    X = N * Hlo * (1 - 1e-12)
    integ = math.pi / A * (1 / (3 * X ** 3) + 3 * math.pi * c / (16 * X ** 4)
                           + 2 * c * c / (5 * X ** 5))
    return pad(4.0 * integ / (Hlo * (1 - 1e-12)))


# ---------------------------------------------------------------- layers
IW = np.arange(-KW + 1, KW + 1, dtype=float)
TI, TJ = [t.ravel() for t in np.meshgrid(IW, IW, indexing="ij")]
IM = np.arange(-KM, KM + 1, dtype=float)
MI, MJ = [t.ravel() for t in np.meshgrid(IM, IM, indexing="ij")]


def cell_bounds(G, x0, x1, y0, y1, L2lo, L2hi, smin):
    al = TI[None, :] - x1[:, None]
    ah = TI[None, :] - x0[:, None]
    bl = TJ[None, :] - y1[:, None]
    bh = TJ[None, :] - y0[:, None]
    slo, shi = quad_iv(G, al, ah, bl, bh, L2lo, L2hi)
    feas = ~(shi < smin).any(axis=1)
    slo = np.maximum(slo, smin)
    return sum_up(wmax(slo, shi), axis=1), feas


def point_values(Gm, xc, yc, L2, smin):
    a, b, m = Gm
    al = TI[None, :] - xc[:, None]
    be = TJ[None, :] - yc[:, None]
    s = a * al * al + b * be * be + 2 * m * al * be + L2
    feas = (s >= smin).all(axis=1)
    v = (2 * s ** -3 - s ** -6).sum(axis=1)
    return np.where(feas, v, -INF)


def layer_max(G, Lint, smin, n0=8, depth=4, tol=0.004):
    """Rigorous upper bound of max_z C(z, L) over L in Lint, admissible z."""
    L2lo = dn(Lint[0] * Lint[0])
    L2hi = up(Lint[1] * Lint[1])
    Gm = ((G[0] + G[1]) / 2, (G[2] + G[3]) / 2, (G[4] + G[5]) / 2)
    L2m = ((Lint[0] + Lint[1]) / 2) ** 2
    g = np.arange(n0) / n0
    X0, Y0 = [t.ravel() for t in np.meshgrid(g, g, indexing="ij")]
    keep = X0 + Y0 <= 1.0
    x0, y0 = X0[keep], Y0[keep]
    w = 1.0 / n0
    x1, y1 = x0 + w, y0 + w
    best = -INF
    final = -INF
    for d in range(depth + 1):
        ub, feas = cell_bounds(G, x0, x1, y0, y1, L2lo, L2hi, smin)
        x0, x1, y0, y1, ub = x0[feas], x1[feas], y0[feas], y1[feas], ub[feas]
        if ub.size == 0:
            break
        pv = point_values(Gm, (x0 + x1) / 2, (y0 + y1) / 2, L2m, smin)
        best = max(best, pv.max())
        if d == depth:
            final = max(final, ub.max())
            break
        done = ub <= best + tol
        if done.any():
            final = max(final, ub[done].max())
        x0, x1, y0, y1 = x0[~done], x1[~done], y0[~done], y1[~done]
        if x0.size == 0:
            break
        xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
        nx0 = np.concatenate([x0, xm, x0, xm])
        nx1 = np.concatenate([xm, x1, xm, x1])
        ny0 = np.concatenate([y0, y0, ym, ym])
        ny1 = np.concatenate([ym, ym, y1, y1])
        k = nx0 + ny0 <= 1.0
        x0, x1, y0, y1 = nx0[k], nx1[k], ny0[k], ny1[k]
    return final  # -INF means no admissible shift


def recip_iv(lo, hi):
    """[1/hi, 1/lo] for 0 < lo <= hi."""
    return dn(1.0 / hi), up(1.0 / lo)


def pow_iv(tl, th, k):
    """[tl^k, th^k] for 0 <= tl <= th, outward rounded."""
    rl, rh = tl, th
    for _ in range(k - 1):
        rl = dn(rl * tl)
        rh = up(rh * th)
    return rl, rh


def wp_iv(s):
    """Interval of w'(s) = 6 s^-7 - 6 s^-4 at the float point(s) s > 0."""
    tl, th = recip_iv(s, s)
    t4l, t4h = pow_iv(tl, th, 4)
    t7l, t7h = pow_iv(tl, th, 7)
    return dn(6.0 * dn(t7l - t4h)), up(6.0 * up(t7h - t4l))


def wpp_up(s):
    """Upper bound of w''(s) = 24 s^-5 - 42 s^-8 at the float point(s) s > 0."""
    tl, th = recip_iv(s, s)
    t5l, t5h = pow_iv(tl, th, 5)
    t8l, t8h = pow_iv(tl, th, 8)
    return up(up(24.0 * t5h) - dn(42.0 * t8l))


S_WP = 1.2050711         # argmin of w' is (7/4)^(1/3) = 1.20507113...
WP_MIN = -1.21934        # <= min w' = -1.2193369...
S_WPP = 1.4094597        # argmax of w'' is (14/5)^(1/3) = 1.40945974...
WPP_MAX = 1.61978        # >= max w'' = 1.6180022...
NG = 32
HW = 0.5 / NG
_g = (np.arange(NG) + 0.5) / NG
_CX, _CY = [t.ravel() for t in np.meshgrid(_g, _g, indexing="ij")]
_k = (_CX - HW) + (_CY - HW) <= 1.0
CX, CY = _CX[_k], _CY[_k]
X0, X1, Y0, Y1 = CX - HW, CX + HW, CY - HW, CY + HW


def iv_scale(G0, G1, t):
    """Interval of g*t for g in [G0,G1] (G0 >= 0) and exact float t."""
    p = G0 * t
    q = G1 * t
    return dn(np.minimum(p, q)), up(np.maximum(p, q))


def layer_grid(G, Lint, smin, Dlo=None):
    """Upper bounds of max_z C(z,L): over all admissible z, and over those
    with 4|z-(u+v)/2|^2 >= Dlo (if Dlo given).  Fixed grid of NG x NG cells
    (x+y<=1 half); per cell min(naive interval bound, 2nd-order Taylor bound)."""
    a0, a1, b0, b1, m0, m1 = G
    L2lo = dn(Lint[0] * Lint[0])
    L2hi = up(Lint[1] * Lint[1])
    # cell intervals
    al = TI[None, :] - X1[:, None]
    ah = TI[None, :] - X0[:, None]
    bl = TJ[None, :] - Y1[:, None]
    bh = TJ[None, :] - Y0[:, None]
    sl, sh = quad_iv(G, al, ah, bl, bh, L2lo, L2hi)
    feas = ~(sh < smin).any(axis=1)
    naive = sum_up(wmax(np.maximum(sl, smin), sh), axis=1)
    ok = (sl > 0).all(axis=1)
    slp = np.where(sl > 0, sl, 1.0)          # placeholder where Taylor is unused
    shp = np.where(sl > 0, sh, 1.0)
    # centre values
    ac = TI[None, :] - CX[:, None]
    bc = TJ[None, :] - CY[:, None]
    scl, sch = quad_iv(G, ac, ac, bc, bc, L2lo, L2hi)
    scl = np.where(sl > 0, scl, 1.0)
    sch = np.where(sl > 0, sch, 1.0)
    fc = sum_up(wmax(scl, sch), axis=1)
    # w' on the centre interval
    pl1, ph1 = wp_iv(scl)
    pl2, ph2 = wp_iv(sch)
    wpl = np.minimum(pl1, pl2)
    wpl = np.where((scl <= S_WP + 1e-6) & (sch >= S_WP - 1e-6), np.minimum(wpl, WP_MIN), wpl)
    wph = np.maximum(ph1, ph2)
    # ds/dx = -2(a al + m be), ds/dy = -2(m al + b be) at the centre
    t1l, t1h = iv_scale(a0, a1, ac)
    t2l, t2h = iv_scale(m0, m1, bc)
    dxl, dxh = dn(-2.0 * up(t1h + t2h)), up(-2.0 * dn(t1l + t2l))
    t1l, t1h = iv_scale(m0, m1, ac)
    t2l, t2h = iv_scale(b0, b1, bc)
    dyl, dyh = dn(-2.0 * up(t1h + t2h)), up(-2.0 * dn(t1l + t2l))
    gxl, gxh = mul_iv(wpl, wph, dxl, dxh)
    gyl, gyh = mul_iv(wpl, wph, dyl, dyh)
    gx = np.maximum(np.abs(sum_dn(gxl, 1)), np.abs(sum_up(gxh, axis=1)))
    gy = np.maximum(np.abs(sum_dn(gyl, 1)), np.abs(sum_up(gyh, axis=1)))
    # sup over the cell of the second-order form
    wps = np.maximum(wp_iv(slp)[1], wp_iv(shp)[1])
    inside = (slp <= S_WPP + 1e-6) & (shp >= S_WPP - 1e-6)
    wpps = np.where(inside, WPP_MAX, np.maximum(wpp_up(slp), wpp_up(shp)))
    spl = up(shp - L2lo)
    q = up(up(np.maximum(wpps, 0.0) * up(4.0 * spl)) + up(2.0 * np.maximum(wps, 0.0)))
    dG = up(up(HW * HW) * up(up(a1 + b1) + up(2.0 * m1)))
    Q = up(sum_up(q, axis=1) * dG)
    taylor = up(up(fc + up(HW * up(gx + gy))) + up(0.5 * Q))
    bound = np.where(ok, np.minimum(naive, taylor), naive)
    if not feas.any():
        return -INF, -INF
    Mall = bound[feas].max()
    if Dlo is None or Dlo <= 0:
        return Mall, Mall
    _, szh = quad_iv(G, X0[:, None] - 0.5, X1[:, None] - 0.5, Y0[:, None] - 0.5,
                     Y1[:, None] - 0.5, 0.0, 0.0)
    far = feas & (up(4.0 * szh[:, 0]) >= Dlo)
    MD = bound[far].max() if far.any() else -INF
    return Mall, MD


def sum_dn(x, axis):
    n = x.shape[axis]
    s = x.sum(axis=axis)
    err = (n + 2) * EPS * np.abs(x).sum(axis=axis)
    return dn(dn(s - err))


def mid_layer(G, L2lo):
    """Upper bound of sum_y 2(|y|^2 + L^2)^-3 (z = 0), window |i|,|j|<=KM."""
    z = np.zeros(1)
    slo, _ = quad_iv(G, MI[None, :] + z[:, None], MI[None, :] + z[:, None],
                     MJ[None, :] + z[:, None], MJ[None, :] + z[:, None], L2lo, L2lo)
    return sum_up(att_up(slo), axis=1)[0]


def plane_C0(G):
    """Upper bound of C0 = sum_{0 != y in P} w(|y|^2); |y|^2 >= a, and >= b if j != 0."""
    a0, a1, b0, b1, m0, m1 = G
    nz = ~((MI == 0) & (MJ == 0))
    I, J = MI[nz][None, :], MJ[nz][None, :]
    slo, shi = quad_iv(G, I, I, J, J, 0.0, 0.0)
    smin = np.where(J == 0, a0, b0)
    if (shi < smin).any():
        return None
    slo = np.maximum(slo, smin)
    return sum_up(wmax(slo, shi), axis=1)[0]


# ---------------------------------------------------------------- box
def tighten(box):
    """Return tightened box or None if provably empty."""
    (a0, a1), (b0, b1), (m0, m1), (h0, h1), (k0, k1) = box
    a1 = min(a1, b1)
    b0 = max(b0, a0)
    m1 = min(m1, a1 / 2)
    k0 = max(k0, h0)
    rho = up(up(a1 + b1) / 4)                       # covering radius^2 bound
    t = dn(SMIN - rho)
    if t > 0:
        h0 = max(h0, dn(math.sqrt(t)) * (1 - 1e-15))
    t = dn(b0 - rho)
    Hlo = dn(h0 + k0)
    if t > 0:
        Hlo = max(Hlo, dn(math.sqrt(t)) * (1 - 1e-15))
    k0 = max(k0, dn(Hlo - h1))
    Hlo = max(Hlo, dn(h0 + k0))
    for lo, hi in ((a0, a1), (b0, b1), (m0, m1), (h0, h1), (k0, k1)):
        if lo > hi:
            return None
    if up(h1 + k1) < Hlo:
        return None
    return ((a0, a1), (b0, b1), (m0, m1), (h0, h1), (k0, k1)), Hlo


def box_bound(box, detail=False):
    r = tighten(box)
    if r is None:
        return -INF, "empty"
    box, Hlo = r
    (a0, a1), (b0, b1), (m0, m1), (h0, h1), (k0, k1) = box
    G = (a0, a1, b0, b1, m0, m1)
    Hhi = up(h1 + k1)
    C0 = plane_C0(G)
    if C0 is None:
        return -INF, "plane"
    tw = tail_const(G, KW)
    tm = tail_const(G, KM + 1)
    total = C0 + tm
    parts = [("C0", C0 + tm)]
    N = int(math.ceil(LFAR / Hlo))
    series = []
    for n in range(0, N + 1):
        # nH + h  = (n+1) h + n h'
        series.append((max(dn(dn((n + 1) * h0) + dn(n * k0)), dn(dn(n * Hlo) + h0)),
                       up(up((n + 1) * h1) + up(n * k1)), SMIN, 1.0, "h%d" % n))
        series.append((max(dn(dn(n * h0) + dn((n + 1) * k0)), dn(dn(n * Hlo) + k0)),
                       up(up(n * h1) + up((n + 1) * k1)), SMIN, 1.0, "k%d" % n))
        if n >= 1:
            series.append((dn(n * Hlo), up(n * Hhi), b0, 2.0, "H%d" % n))
    Dlo = max(0.0, dn(b0 - up(Hhi * Hhi)))
    adj = {}
    for Llo, Lhi, smin, wt, name in series:
        if name in ("h0", "k0"):
            M, MD = layer_grid(G, (Llo, Lhi), smin, Dlo)
            if M == -INF:
                return -INF, "layer " + name
            adj[name] = (up(M + tw), up(MD + tw) if MD > -INF else -INF)
            continue
        if Llo < LCUT:
            v, _ = layer_grid(G, (Llo, Lhi), smin)
            if v == -INF:
                return -INF, "layer " + name
            v = up(v + tw)
        else:
            v = up(mid_layer(G, dn(Llo * Llo)) + tm)
        total = up(total + up(wt * v))
        parts.append((name, wt * v))
    (Mh, MDh), (Mk, MDk) = adj["h0"], adj["k0"]
    # at least one of p, q has 4 s_z >= D (Bai's coupling)
    pair = max(up(MDh + Mk), up(Mh + MDk))
    if pair == -INF:
        return -INF, "coupling"
    total = up(total + pair)
    parts.append(("pair", pair))
    ft = far_tail(G, Hlo, N)
    total = up(total + ft)
    parts.append(("far", ft))
    if detail:
        return total, parts
    return total, "ok"


# ------------------------------------------------- centred (mean-value) form
SIG = np.array([[(s >> i) & 1 for i in range(5)] for s in range(32)], dtype=bool)


def wp_range(sl, sh):
    """Interval containing w'(s) for all s in [sl, sh], 0 < sl."""
    l1, h1 = wp_iv(sl)
    l2, h2 = wp_iv(sh)
    lo = np.minimum(l1, l2)
    lo = np.where((sl <= S_WP + 1e-6) & (sh >= S_WP - 1e-6), np.minimum(lo, WP_MIN), lo)
    return lo, np.maximum(h1, h2)


def lin_terms(glo, ghi, hw):
    """glo, ghi: (..., 5) slope intervals; hw: (5,) half-widths.
    Returns (..., 32): upper bound of sum_v slope_v * delta_v at each vertex."""
    plus = up(ghi * hw)                  # delta_v = +hw_v
    minus = up(-glo * hw)                # delta_v = -hw_v
    t = np.where(SIG, plus[..., None, :], minus[..., None, :])
    return sum_up(t, axis=-1)


def grad_sum(wl, wh, dl, dh):
    pl, ph = mul_iv(wl, wh, dl, dh)
    return sum_dn(pl, -1), sum_up(ph, axis=-1)


def layer_mv(box, Gc, hw, ch, ck, Lt, smin, cells, Dlo=None):
    """Per-cell data for the layer at height L = ch*h + ck*h'.

    Returns feas (nc,), naive (nc,), T (nc, 32) with T[c, sigma] an upper bound
    of C(z, L) for z in cell c, valid for every parameter point whose offset
    from the centre Gc lies in the orthant sigma (so the bound at the true point
    is <= max over vertices), and far (nc,) flag 4 s_z >= D possible."""
    (a0, a1), (b0, b1), (m0, m1), (h0, h1), (k0, k1) = box
    G = (a0, a1, b0, b1, m0, m1)
    ac_, bc_, mc_, hc_, kc_ = Gc
    CX, CY, HW = cells
    X0, X1, Y0, Y1 = CX - HW, CX + HW, CY - HW, CY + HW
    L2lo = dn(Lt[0] * Lt[0])
    L2hi = up(Lt[1] * Lt[1])
    # naive cell bound (tightened L), feasibility
    al = TI[None, :] - X1[:, None]
    ah = TI[None, :] - X0[:, None]
    bl = TJ[None, :] - Y1[:, None]
    bh = TJ[None, :] - Y0[:, None]
    sl, sh = quad_iv(G, al, ah, bl, bh, L2lo, L2hi)
    feas = ~(sh < smin).any(axis=1)
    naive = sum_up(wmax(np.maximum(sl, smin), sh), axis=1)
    # box L range for the mean-value segment
    Lb0 = dn(dn(ch * h0) + dn(ck * k0))
    Lb1 = up(up(ch * h1) + up(ck * k1))
    Lb2lo, Lb2hi = dn(Lb0 * Lb0), up(Lb1 * Lb1)
    ac = TI[None, :] - CX[:, None]
    bc = TJ[None, :] - CY[:, None]
    sbl, sbh = quad_iv(G, ac, ac, bc, bc, Lb2lo, Lb2hi)
    sll, _ = quad_iv(G, al, ah, bl, bh, min(L2lo, Lb2lo), max(L2hi, Lb2hi))
    ok = (sll > 0).all(axis=1)
    pos = sll > 0
    sbl = np.where(pos, sbl, 1.0)
    sbh = np.where(pos, sbh, 1.0)
    slp = np.where(pos, sl, 1.0)
    shp = np.where(pos, sh, 1.0)
    # point value at the centre
    Lc = ch * hc_ + ck * kc_
    Gp = (ac_, ac_, bc_, bc_, mc_, mc_)
    spl, sph = quad_iv(Gp, ac, ac, bc, bc, dn(Lc * Lc), up(Lc * Lc))
    spl = np.where(pos, spl, 1.0)
    sph = np.where(pos, sph, 1.0)
    fc = sum_up(wmax(spl, sph), axis=1)
    # slopes in (a, b, m, h, h') along the segment (z = centre)
    wl, wh = wp_range(sbl, sbh)
    da = sq_iv(ac, ac)
    db = sq_iv(bc, bc)
    pm = mul_iv(ac, ac, bc, bc)
    dm = (2.0 * pm[0], 2.0 * pm[1])
    dh = (np.full_like(ac, dn(2.0 * ch * Lb0)), np.full_like(ac, up(2.0 * ch * Lb1)))
    dk = (np.full_like(ac, dn(2.0 * ck * Lb0)), np.full_like(ac, up(2.0 * ck * Lb1)))
    glo = np.empty((CX.size, 5))
    ghi = np.empty((CX.size, 5))
    for v, (dl_, dh_) in enumerate((da, db, dm, dh, dk)):
        glo[:, v], ghi[:, v] = grad_sum(wl, wh, dl_, dh_)
    lin = lin_terms(glo, ghi, hw)
    # z part: gradient at the centre (tightened box), Hessian sup over the cell
    scl, sch = quad_iv(G, ac, ac, bc, bc, L2lo, L2hi)
    scl = np.where(pos, scl, 1.0)
    sch = np.where(pos, sch, 1.0)
    wpl, wph = wp_range(scl, sch)
    t1l, t1h = iv_scale(a0, a1, ac)
    t2l, t2h = iv_scale(m0, m1, bc)
    dxl, dxh = dn(-2.0 * up(t1h + t2h)), up(-2.0 * dn(t1l + t2l))
    t1l, t1h = iv_scale(m0, m1, ac)
    t2l, t2h = iv_scale(b0, b1, bc)
    dyl, dyh = dn(-2.0 * up(t1h + t2h)), up(-2.0 * dn(t1l + t2l))
    gxl, gxh = grad_sum(wpl, wph, dxl, dxh)
    gyl, gyh = grad_sum(wpl, wph, dyl, dyh)
    gx = np.maximum(np.abs(gxl), np.abs(gxh))
    gy = np.maximum(np.abs(gyl), np.abs(gyh))
    wps = wp_range(slp, shp)[1]
    inside = (slp <= S_WPP + 1e-6) & (shp >= S_WPP - 1e-6)
    wpps = np.where(inside, WPP_MAX, np.maximum(wpp_up(slp), wpp_up(shp)))
    spn = up(shp - L2lo)
    q = up(up(np.maximum(wpps, 0.0) * up(4.0 * spn)) + up(2.0 * np.maximum(wps, 0.0)))
    dG = up(up(HW * HW) * up(up(a1 + b1) + up(2.0 * m1)))
    zpart = up(up(HW * up(gx + gy)) + up(0.5 * up(sum_up(q, axis=1) * dG)))
    T = up(up(fc + zpart)[:, None] + lin)
    use_naive = (~ok) | (T.max(axis=1) >= naive)
    T = np.where(use_naive[:, None], naive[:, None], T)
    far = None
    if Dlo is not None and Dlo > 0:
        _, szh = quad_iv(G, X0[:, None] - 0.5, X1[:, None] - 0.5,
                         Y0[:, None] - 0.5, Y1[:, None] - 0.5, 0.0, 0.0)
        far = up(4.0 * szh[:, 0]) >= Dlo
    return feas, T, far


NG0 = 16
HW0 = 0.5 / NG0
_g0 = (np.arange(NG0) + 0.5) / NG0
_A, _B = [t.ravel() for t in np.meshgrid(_g0, _g0, indexing="ij")]
_k0 = (_A - HW0) + (_B - HW0) <= 1.0
CX0, CY0 = _A[_k0], _B[_k0]


def layer_ref(box, Gc, hw, ch, ck, Lt, smin, Dlo=None, rounds=2, gap=(0.12, 0.04)):
    """Layer maxima over vertices (32,), for all z and for D-restricted z, with
    adaptive refinement of the cells within gap[r] of the current maximum
    (and of far cells within gap[r] of the current restricted maximum).
    A refined cell is replaced by its four children, so the leaves always
    cover the half square x + y <= 1 (cells entirely above it dropped)."""
    cells = (CX0, CY0, np.full(CX0.size, HW0))
    leavesT, leavesF = [], []
    if Dlo is not None and Dlo > 0:
        rounds, gap = 4, (0.2, 0.08, 0.04, 0.02)
    for r in range(rounds + 1):
        feas, T, far = layer_mv(box, Gc, hw, ch, ck, Lt, smin, cells, Dlo)
        CX, CY, HW = cells
        if far is None:
            far = np.ones(CX.size, bool)
        CX, CY, HW, T, far = CX[feas], CY[feas], HW[feas], T[feas], far[feas]
        if CX.size == 0:
            break
        if r == rounds:
            leavesT.append(T)
            leavesF.append(far)
            break
        cur = max([t.max() for t in leavesT if t.size] + [T.max()])
        top = T.max(axis=1) >= cur - gap[r]
        if Dlo is not None and Dlo > 0 and far.any():
            curD = max([t[f].max() for t, f in zip(leavesT, leavesF) if f.any()] + [T[far].max()])
            top |= far & (T.max(axis=1) >= curD - gap[r])
        leavesT.append(T[~top])
        leavesF.append(far[~top])
        CX, CY, HW = CX[top], CY[top], HW[top]
        h2 = HW / 2
        nx = np.concatenate([CX - h2, CX + h2, CX - h2, CX + h2])
        ny = np.concatenate([CY - h2, CY - h2, CY + h2, CY + h2])
        nh = np.concatenate([h2, h2, h2, h2])
        k = (nx - nh) + (ny - nh) <= 1.0
        cells = (nx[k], ny[k], nh[k])
    T = np.concatenate(leavesT) if leavesT else np.zeros((0, 32))
    F = np.concatenate(leavesF) if leavesF else np.zeros(0, bool)
    if T.shape[0] == 0:
        return None, None
    M = T.max(axis=0)
    MD = T[F].max(axis=0) if F.any() else np.full(32, -INF)
    return M, MD


def plane_mv(box, Gc, hw):
    """(32,) upper bounds of C0 (centred form or naive, whichever is smaller)."""
    (a0, a1), (b0, b1), (m0, m1), _, _ = box
    G = (a0, a1, b0, b1, m0, m1)
    nz = ~((MI == 0) & (MJ == 0))
    I, J = MI[nz][None, :], MJ[nz][None, :]
    sl, sh = quad_iv(G, I, I, J, J, 0.0, 0.0)
    smin = np.where(J == 0, a0, b0)
    if (sh < smin).any():
        return None
    naive = sum_up(wmax(np.maximum(sl, smin), sh), axis=1)[0]
    Gp = (Gc[0], Gc[0], Gc[1], Gc[1], Gc[2], Gc[2])
    pl, ph = quad_iv(Gp, I, I, J, J, 0.0, 0.0)
    fc = sum_up(wmax(pl, ph), axis=1)[0]
    wl, wh = wp_range(sl, sh)
    glo = np.zeros((1, 5))
    ghi = np.zeros((1, 5))
    pm = mul_iv(I, I, J, J)
    for v, (dl_, dh_) in enumerate((sq_iv(I, I), sq_iv(J, J), (2.0 * pm[0], 2.0 * pm[1]))):
        gl, gh = grad_sum(wl, wh, dl_, dh_)
        glo[0, v], ghi[0, v] = gl[0], gh[0]
    T = up(fc + lin_terms(glo, ghi, hw)[0])
    if T.max() >= naive:
        return np.full(32, naive)
    return T


def box_bound2(box, detail=False):
    r = tighten(box)
    if r is None:
        return -INF, "empty"
    box, Hlo = r
    (a0, a1), (b0, b1), (m0, m1), (h0, h1), (k0, k1) = box
    G = (a0, a1, b0, b1, m0, m1)
    Gc = tuple((lo + hi) / 2 for lo, hi in box)
    hw = np.array([up(max(hi - c, c - lo)) for (lo, hi), c in zip(box, Gc)])
    Hhi = up(h1 + k1)
    C0 = plane_mv(box, Gc, hw)
    if C0 is None:
        return -INF, "plane"
    tw = tail_const(G, KW)
    tm = tail_const(G, KM + 1)
    vec = up(C0 + tm)                 # (32,) vertex-wise running total
    const = 0.0
    parts = [("C0", C0.max() + tm)]
    N = int(math.ceil(LFAR / Hlo))
    Dlo = max(0.0, dn(b0 - up(Hhi * Hhi)))
    adj = {}
    for n in range(0, N + 1):
        lay = [((max(dn(dn((n + 1) * h0) + dn(n * k0)), dn(dn(n * Hlo) + h0)),
                 up(up((n + 1) * h1) + up(n * k1))), n + 1, n, SMIN, 1.0, "h%d" % n),
               ((max(dn(dn(n * h0) + dn((n + 1) * k0)), dn(dn(n * Hlo) + k0)),
                 up(up(n * h1) + up((n + 1) * k1))), n, n + 1, SMIN, 1.0, "k%d" % n)]
        if n >= 1:
            lay.append(((dn(n * Hlo), up(n * Hhi)), n, n, b0, 2.0, "H%d" % n))
        for Lt, ch, ck, smin, wt, name in lay:
            if Lt[0] < LCUT:
                isadj = name in ("h0", "k0")
                M, MD = layer_ref(box, Gc, hw, ch, ck, Lt, smin, Dlo if isadj else None)
                if M is None:
                    return -INF, "layer " + name
                M = up(M + tw)
                if isadj:
                    MD = up(MD + tw) if Dlo > 0 else M
                    adj[name] = (M, MD)
                    continue
                vec = up(vec + up(wt * M))
                parts.append((name, wt * M.max()))
            else:
                v = up(mid_layer(G, dn(Lt[0] * Lt[0])) + tm)
                const = up(const + up(wt * v))
                parts.append((name, wt * v))
    (Mh, MDh), (Mk, MDk) = adj["h0"], adj["k0"]
    pair = np.maximum(up(MDh + Mk), up(Mh + MDk))
    vec = up(vec + pair)
    parts.append(("pair", pair.max()))
    ft = far_tail(G, Hlo, N)
    const = up(const + ft)
    parts.append(("far", ft))
    total = up(vec.max() + const)
    if not np.isfinite(total):
        return -INF, "coupling"
    if detail:
        return total, parts
    return total, "ok"


WTS = np.array([1.0, 1.0, 1.0, 1.5, 1.5])


def split(box):
    w = np.array([hi - lo for lo, hi in box]) * WTS
    i = int(np.argmax(w))
    lo, hi = box[i]
    mid = (lo + hi) / 2
    b1 = list(box)
    b2 = list(box)
    b1[i] = (lo, mid)
    b2[i] = (mid, hi)
    return tuple(b1), tuple(b2)


def cover(box, maxdepth=60, thresh=THRESH):
    stack = [(box, 0)]
    stats = {"boxes": 0, "closed": 0, "empty": 0, "maxdepth": 0, "worst": -INF}
    fails = []
    while stack:
        bx, d = stack.pop()
        stats["boxes"] += 1
        stats["maxdepth"] = max(stats["maxdepth"], d)
        val, why = box_bound2(bx)
        if val == -INF:
            stats["empty"] += 1
            continue
        if val < thresh:
            stats["closed"] += 1
            stats["worst"] = max(stats["worst"], val)
            continue
        if d >= maxdepth:
            fails.append((bx, val))
            continue
        b1, b2 = split(bx)
        stack.append((b2, d + 1))
        stack.append((b1, d + 1))
    return stats, fails


# dyadic outer box containing the region (0.71875 < 0.72)
# float(0.72) < 0.72, float(0.54) > 0.54, float(1.3) > 1.3: the box contains the region
START = ((0.72, 2.0), (0.72, 2.0), (0.0, 1.0), (0.0, 0.54), (0.0, 1.3))


def initial_boxes(k):
    boxes = [START]
    for _ in range(k):
        boxes = [c for b in boxes for c in split(b)]
    return boxes


def _work(args):
    bx, thresh = args
    t = time.time()
    st, fails = cover(bx, thresh=thresh)
    st["sec"] = time.time() - t
    return bx, st, fails


if __name__ == "__main__":
    from multiprocessing import Pool
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    thresh = float(sys.argv[3]) if len(sys.argv) > 3 else THRESH
    boxes = initial_boxes(k)
    print("initial boxes", len(boxes), "threshold", thresh, flush=True)
    t0 = time.time()
    tot = {"boxes": 0, "closed": 0, "empty": 0, "maxdepth": 0, "worst": -INF}
    allfails = []
    with Pool(nproc) as pool:
        for i, (bx, st, fails) in enumerate(pool.imap_unordered(_work, [(b, thresh) for b in boxes])):
            for key in ("boxes", "closed", "empty"):
                tot[key] += st[key]
            tot["maxdepth"] = max(tot["maxdepth"], st["maxdepth"])
            tot["worst"] = max(tot["worst"], st["worst"])
            allfails += fails
            if (i + 1) % max(1, len(boxes) // 20) == 0:
                print(i + 1, tot, "fails", len(allfails), "%.0fs" % (time.time() - t0), flush=True)
    print("TOTAL", tot, "fails", len(allfails), "%.0fs" % (time.time() - t0))
    for bx, v in allfails[:20]:
        print("FAIL", bx, v)
    print("RESULT", "PASS" if not allfails else "FAIL")
