#!/usr/bin/env python3
"""Compactness for three atoms per cell (N = 3).

X = (t1+L) u (t2+L) u (t3+L), L any 3D lattice.  W = 2(-E) is the per-atom
sum of w(s) = 2 s^-3 - s^-6 over squared distances s.  Hypothesis
E <= -8.61, i.e. W >= 17.22; by record 179a (N <= 3) every squared distance
is > 147/200.  We prove W < 17.22 in

  wide : b >= B0                       (b = second minimum of L, squared)
  tall : b <= B0 and some layer gap >= H1   (layers parallel to the plane P
                                             of the two shortest vectors)

Every quantity is an upper bound: float64 with outward rounding of every
interval endpoint (relative 2^-48), a margin 1e-13 (2t^-3 + t^-6) on every
evaluation of w, a margin 1e-12 * sum|terms| on every sum, and explicit
analytic tails.  Usage:
  python3 compact3.py wide B0 [--amax A]
  python3 compact3.py tall B0 H1 [--procs n]
"""
import sys, math, argparse
import numpy as np

S0 = float(np.nextafter(0.735, 0.0))      # <= 147/200
THR = 17.22
UP = 1.0 + 2.0 ** -48
DN = 1.0 - 2.0 ** -48
REL = 1e-12
I = J = K = 12                            # explicit window |index| <= 12
NX = 32                                   # offset cells on [0, 1/2]

EDGES = np.concatenate([np.arange(0, 4, 1 / 256), np.arange(4, 20, 1 / 16),
                        np.arange(20, 256, 1 / 2), [256.0]])
NB = len(EDGES)
BLO = EDGES
BHI = np.append(EDGES[1:], np.inf)


def wval(t):
    t3 = t * t * t
    return 2.0 / t3 - 1.0 / (t3 * t3) + 1e-13 * (2.0 / t3 + 1.0 / (t3 * t3))


def wmax(lo, hi):
    """sup of w on [max(lo,S0), hi]; -inf if empty.  lo, hi arrays."""
    lo = np.asarray(lo, float)
    hi = np.asarray(hi, float)
    lo2 = np.maximum(lo, S0)
    out = np.full(lo.shape, -np.inf)
    feas = lo2 <= hi
    c1 = feas & (hi <= 1.0)
    c2 = feas & (lo2 >= 1.0) & ~c1
    c3 = feas & ~c1 & ~c2
    with np.errstate(divide='ignore', invalid='ignore'):
        out[c1] = wval(hi[c1])
        out[c2] = wval(lo2[c2])
    out[c3] = 1.0
    return out


def offsets(n):
    """|i + x| for i in [-n, n], x in each of NX cells of [0, 1/2].
    Returns (mlo, mhi) of shape (NX, 2n+1)."""
    xl = np.arange(NX) / (2 * NX)
    xh = (np.arange(NX) + 1) / (2 * NX)
    i = np.arange(-n, n + 1)
    mlo = np.where(i >= 0, i[None, :] + xl[:, None], -i[None, :] - xh[:, None])
    mhi = np.where(i >= 0, i[None, :] + xh[:, None], -i[None, :] - xl[:, None])
    return mlo, mhi


MLO, MHI = offsets(12)


def tsum(terms, axis):
    """sum with rounding margin; -inf propagates."""
    s = terms.sum(axis=axis)
    with np.errstate(invalid='ignore'):
        mag = np.where(np.isfinite(terms), np.abs(terms), 0.0).sum(axis=axis)
    return s + REL * mag


def suffix_max(v):
    return np.maximum.accumulate(v[::-1])[::-1]


def look(tab, t):
    t = np.maximum(t, 0.0)
    idx = np.searchsorted(EDGES, t, side='right') - 1
    return tab[np.clip(idx, 0, NB - 1)]


def row_tail(alo):
    return 4.0 / alo ** 3 / (5 * (I - 0.5) ** 5) * (1 + 1e-9)


def build_P_raw(alo, ahi):
    """raw[k] >= sup of a full row sum sum_i w(rho^2 + a (i+x)^2) over
    rho^2 in [BLO[k], BHI[k]], any x, a in [alo, ahi], all terms >= S0
    (-inf if no such row is separated from the origin)."""
    slo = (BLO[:, None, None] + alo * MLO[None] ** 2) * DN
    with np.errstate(invalid='ignore'):
        shi = (BHI[:, None, None] + ahi * MHI[None] ** 2) * UP
    terms = wmax(slo, shi)
    cell = tsum(terms, 2) + row_tail(alo)
    return cell.max(axis=1)


def build_P(alo, ahi):
    """P[k] >= the same sup over all rho^2 >= BLO[k] (non-increasing)."""
    return suffix_max(build_P_raw(alo, ahi))


class RangeMax:
    """max of raw[l..r] (inclusive), vectorised sparse table."""
    def __init__(self, raw):
        self.t = [raw]
        k = 1
        while 2 * k <= len(raw):
            p = self.t[-1]
            self.t.append(np.maximum(p[:-k], p[k:]))
            k *= 2

    def __call__(self, l, r):
        n = r - l + 1
        lev = np.floor(np.log2(n)).astype(int)
        out = np.empty(l.shape)
        for L in np.unique(lev):
            sel = lev == L
            tab = self.t[L]
            out[sel] = np.maximum(tab[l[sel]], tab[r[sel] - (1 << L) + 1])
        return out


def binidx(t):
    t = np.maximum(t, 0.0)
    return np.clip(np.searchsorted(EDGES, t, side='right') - 1, 0, NB - 1)


def layer_int(rmP, alo, Dlo, Dhi, Llo, Lhi):
    """upper bound for a translate of the plane (row spacing^2 in [Dlo, Dhi],
    any offsets) whose squared height lies in [Llo, Lhi]: rows at squared
    perpendicular distance in [Llo + Dlo m_lo^2, Lhi + Dhi m_hi^2] are bounded
    by the max of the raw row table over the bins meeting that interval.
    Llo, Lhi: arrays (G,).  Returns array (G,)."""
    lo = (Llo[:, None, None] + Dlo * MLO[None] ** 2) * DN
    with np.errstate(invalid='ignore'):
        hi = (Lhi[:, None, None] + Dhi * MHI[None] ** 2) * UP
    l = binidx(lo)
    r = np.maximum(np.where(np.isfinite(hi), binidx(hi), NB - 1), l)
    vals = rmP(l.ravel(), r.ravel()).reshape(l.shape)
    cell = tsum(vals, 2) + tail_Q(alo, Dlo)
    return cell.max(axis=1)


def tail_Q(alo, D):
    a, n = alo, J - 0.5
    return 2 * (2 * D ** -3 / (5 * n ** 5)
                + 3 * math.pi / (4 * math.sqrt(a)) * D ** -2.5 / (4 * n ** 4)) * (1 + 1e-9)


def Qb_coef(alo, D):
    """Q(t) <= 2 t^-3 + c1 t^-5/2 + c2 t^-2 for any layer at squared height t."""
    c1 = 0.75 * math.pi * (alo ** -0.5 + D ** -0.5)
    c2 = math.pi / math.sqrt(alo * D)
    return c1 * (1 + 1e-9), c2 * (1 + 1e-9)


def tail_C(alo, D, E):
    c1, c2 = Qb_coef(alo, D)
    n = K - 0.5
    return 2 * (2 * E ** -3 / (5 * n ** 5) + c1 * E ** -2.5 / (4 * n ** 4)
                + c2 * E ** -2 / (3 * n ** 3)) * (1 + 1e-9)


def build_Q(Ptab, alo, D):
    """Q[k] >= sup over a plane of parallel rows (row spacing^2 >= D, any
    offsets) at squared distance >= BLO[k] of the sum of its rows."""
    t = (BLO[:, None, None] + D * MLO[None] ** 2) * DN
    vals = look(Ptab, t)
    cell = tsum(vals, 2) + tail_Q(alo, D)
    return suffix_max(cell.max(axis=1))


def origin_row(alo, ahi):
    i = np.arange(1, I + 1, dtype=float)
    terms = wmax(alo * i * i * DN, ahi * i * i * UP)
    return 2 * float(tsum(terms, 0)) + row_tail(alo)


# ---------------------------------------------------------------- wide case
def wide_box(alo, ahi, B0, Ptab=None):
    if Ptab is None:
        Ptab = build_P(alo, ahi)
    D = max(B0 - ahi / 4.0, 0.75 * alo) * DN       # Lambda' minimum >= b - a/4 >= 3a/4
    E = 0.75 * D * DN                               # line spacing^2 >= 3d/4
    Qtab = build_Q(Ptab, alo, D)
    j = np.arange(1, J + 1, dtype=float)
    own = (origin_row(alo, ahi)
           + 2 * float(tsum(look(Ptab, D * j * j * DN), 0)) + tail_Q(alo, D)
           + 2 * float(tsum(look(Qtab, E * j * j * DN), 0)) + tail_C(alo, D, E))
    t = E * MLO ** 2 * DN                           # (NX, 2K+1)
    cos = float(tsum(look(Qtab, t), 1).max()) + tail_C(alo, D, E)
    return own + 2 * cos, own, cos, D


def run_wide(B0, amax, out):
    boxes = []
    a = 0.734375
    while a < 2.0:
        boxes.append((a, a + 1 / 128)); a += 1 / 128
    while a < amax:
        boxes.append((a, a + 1 / 32)); a += 1 / 32
    boxes.append((amax, math.inf))
    worst, bad = -1e9, 0
    for alo, ahi in boxes:
        W, own, cos, D = wide_box(alo, ahi, B0)
        if W >= THR:
            bad += 1
        if W > worst:
            worst, wb = W, (alo, ahi, own, cos, D)
    print(f"wide case b >= {B0}: {len(boxes)} a-boxes, max bound {worst:.8f} at a in "
          f"[{wb[0]}, {wb[1]}] (own {wb[2]:.6f}, coset {wb[3]:.6f} each, D {wb[4]:.6f}); "
          f"boxes not below {THR}: {bad}", file=out)
    print("RESULT:", "ALL BOXES BELOW 17.22" if bad == 0 else "FAILED", file=out)
    return bad == 0


# ---------------------------------------------------------------- tall case
GCELLS = 64                                   # small gaps: 64 cells on [0, 2] + [2, inf)


def tall_box(alo, ahi, blo, bhi, mlo, mhi, H1, Ptab, rmP):
    D = max(blo - mhi * mhi / alo, 0.75 * alo) * DN  # row spacing^2 in P
    Qtab = build_Q(Ptab, alo, D)
    # covering radius^2 of P (circumradius of the acute triangle 0,u,v)
    den = (alo * blo - mhi * mhi) * DN
    r1 = ahi * bhi * (ahi + bhi - 2 * mlo) / (4 * den) * UP if den > 0 else math.inf
    rc = min(r1, (ahi + bhi) / 4 * UP)
    g0sq = max(0.0, (S0 - rc) * DN)
    g0 = math.sqrt(g0sq) * DN
    # own plane: origin row, first side rows (two bounds), other rows
    side_P = 2 * float(look(Ptab, np.array([D]))[0])
    n = np.arange(1, I + 1, dtype=float)
    lowb = np.concatenate([[blo, blo], blo + alo * n * n, blo + alo * n * (n + 1)]) * DN
    side_U = 2 * (float(tsum(wmax(lowb, np.full(lowb.shape, np.inf)), 0)) + row_tail(alo))
    j = np.arange(2, J + 1, dtype=float)
    own = (origin_row(alo, ahi) + min(side_P, side_U)
           + 2 * float(tsum(look(Ptab, D * j * j * DN), 0)) + tail_Q(alo, D))
    # other layers: average over the three atoms of a period; gap 3 is >= H1,
    # every gap >= g0.  Windows that contain gap 3: eta_{i,n} >= c H1 + (n-c) g0
    # (c = number of copies of gap 3 in the window), monotone table.  The three
    # windows made of small gaps only (g1, g2, g1+g2) are treated with g1, g2 as
    # grid variables and the height-interval bound layer_int.
    NMAX = 60
    lbs = []
    for i in range(3):
        for nn in range(1, NMAX + 1):
            c = sum(1 for m in range(i, i + nn) if m % 3 == 2)
            if c == 0:
                continue                      # windows (0,1), (1,1), (0,2)
            lbs.append((c * H1 + (nn - c) * g0) * DN)
    lbs = np.array(lbs)
    layers = (2.0 / 3.0) * float(tsum(look(Qtab, lbs * lbs * DN), 0))
    Dhi = max(bhi - mlo * mlo / ahi, 0.0) * UP
    G = GCELLS                                # gap cells [k/32, (k+1)/32], last open
    glo = np.arange(G + 1) / 32.0
    ghi = np.append(np.arange(1, G + 1) / 32.0, np.inf)
    glo = np.maximum(glo, g0)
    ok = glo <= ghi
    q1 = layer_int(rmP, alo, D, Dhi, glo * glo * DN, ghi * ghi * UP)
    q1 = np.where(ok, q1, -np.inf)
    slo = (glo[:, None] + glo[None, :]) * DN
    shi = (ghi[:, None] + ghi[None, :]) * UP
    q2 = layer_int(rmP, alo, D, Dhi, (slo * slo * DN).ravel(),
                   (shi * shi * UP).ravel()).reshape(slo.shape)
    pair = q1[:, None] + q1[None, :] + q2
    pm = float(pair.max())
    layers += (2.0 / 3.0) * (pm + REL * abs(pm))
    c1, c2 = Qb_coef(alo, D)
    r, N2 = 3.0 / H1, NMAX - 2
    tail = 2 * (2 * r ** 6 * N2 ** -5 / 5 + c1 * r ** 5 * N2 ** -4 / 4
                + c2 * r ** 4 * N2 ** -3 / 3) * (1 + 1e-9)
    return own + layers + tail, own, layers, g0, D


def tall_worker(args):
    alo, ahi, B0, H1 = args
    raw = build_P_raw(alo, ahi)
    Ptab, rmP = suffix_max(raw), RangeMax(raw)
    res = []
    bstep = 1 / 32
    b = max(alo, 0.734375)
    b = math.floor(b / bstep) * bstep
    while b < B0:
        blo, bhi = max(b, alo), min(b + bstep, B0)
        if bhi >= alo:
            for q in range(4):
                mlo, mhi = q * ahi / 8, (q + 1) * ahi / 8
                W, own, lay, g0, D = tall_box(alo, ahi, blo, bhi, mlo, mhi, H1, Ptab, rmP)
                res.append((W, alo, ahi, blo, bhi, mlo, mhi, own, lay, g0))
        b += bstep
    return res


def run_tall(B0, H1, procs, out):
    from multiprocessing import Pool
    tasks = []
    a = 0.734375
    while a < B0:
        tasks.append((a, min(a + 1 / 64, B0), B0, H1)); a += 1 / 64
    allres = []
    with Pool(procs) as pool:
        for rs in pool.imap_unordered(tall_worker, tasks):
            allres.extend(rs)
            if rs:
                m = max(rs)
                print(f"  a [{m[1]:.6f},{m[2]:.6f}]: {len(rs)} boxes, max {m[0]:.6f}",
                      file=sys.stderr, flush=True)
    bad = sum(1 for r in allres if r[0] >= THR)
    allres.sort(reverse=True)
    for r in allres[:8]:
        print("  top box: bound %.8f a [%.6f,%.6f] b [%.6f,%.6f] m [%.6f,%.6f]" % r[:7], file=out)
    w = allres[0]
    print(f"tall case b <= {B0}, some gap >= {H1}: {len(allres)} boxes, max bound {w[0]:.8f} "
          f"at a [{w[1]:.6f},{w[2]:.6f}] b [{w[3]:.6f},{w[4]:.6f}] m [{w[5]:.6f},{w[6]:.6f}] "
          f"(own plane {w[7]:.6f}, other layers {w[8]:.6f}, g0 {w[9]:.6f}); "
          f"boxes not below {THR}: {bad}", file=out)
    print("RESULT:", "ALL BOXES BELOW 17.22" if bad == 0 else "FAILED", file=out)
    return bad == 0


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('case', choices=['wide', 'tall'])
    ap.add_argument('B0', type=float)
    ap.add_argument('H1', type=float, nargs='?', default=None)
    ap.add_argument('--amax', type=float, default=6.0)
    ap.add_argument('--procs', type=int, default=8)
    o = ap.parse_args()
    if o.case == 'wide':
        run_wide(o.B0, o.amax, sys.stdout)
    else:
        run_tall(o.B0, o.H1, o.procs, sys.stdout)
