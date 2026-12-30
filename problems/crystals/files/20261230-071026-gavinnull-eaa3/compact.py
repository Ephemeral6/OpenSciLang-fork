#!/usr/bin/env python3
"""Independent check of the compactness claim in Bai's two-atoms-per-cell proof
(PROOF.md, "A separation and compactness certificate"): for a two-site crystal
X = Lambda u (Lambda + t) whose squared distances are all >= 0.72,
  (wide) b >= 1.95                      implies  sum_{x in X, x != 0} w(|x|^2) < 17.22,
  (tall) b <= 2, h' >= 1.30, h <= h'    implies  the same,
where w(s) = 2 s^-3 - s^-6 = -V(sqrt s).  The left side is twice the score -E.

Method (own implementation, written from the mathematical statements only):
nested row / layer upper bounds with offsets maximised independently, a P-table
in bins of the perpendicular squared distance of a row, and an explicit tail.
Arithmetic: binary64 with one outward nextafter step after every rounded
operation (chained products are rounded after each factor) and a relative slack on every sum (see README section of the record).

usage:  python3 compact.py wide|tall|both [--b0 1.95] [--h1 1.30] [--quiet]
        --b0 / --h1 change the case thresholds (negative controls).
"""
import sys
import numpy as np
from fractions import Fraction as Fr

N = 12                     # retained indices |i|,|j|,|k| <= N
NX = 32                    # offset cells of width 1/64 on [0, 1/2]


def dn(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


def fdn(q):
    """largest float <= the rational q"""
    q = Fr(q)
    f = float(q)
    return f if Fr(f) <= q else float(dn(f))


def fup(q):
    q = Fr(q)
    f = float(q)
    return f if Fr(f) >= q else float(up(f))


S72 = fdn(Fr(72, 100))


def wup(y):
    """upper bound for w at the float y > 0 (y may be +inf)"""
    y = np.asarray(y, dtype=float)
    t = 1.0 / (y * y * y)
    return 2.0 * t - t * t + 1e-13 * (2.0 * t + t * t) + 1e-300


def tb(lo, hi):
    """upper bound of w on [lo, hi] intersected with [0.72, inf), lo <= hi floats
    that are valid lower/upper bounds; w increases on (0,1], decreases on [1,inf)."""
    lo = np.asarray(lo, dtype=float)
    hi = np.asarray(hi, dtype=float)
    r = np.ones(np.broadcast(lo, hi).shape)
    lo = np.broadcast_to(lo, r.shape)
    hi = np.broadcast_to(hi, r.shape)
    m1 = hi < 1.0
    r[m1] = wup(np.maximum(hi[m1], S72))
    m2 = lo > 1.0
    r[m2] = wup(lo[m2])
    return r


def U(lo):
    """upper bound for w(s) for every s >= lo"""
    return tb(lo, np.full(np.shape(lo), np.inf))


def ssum(v, axis):
    """upper bound of an exact sum of floats"""
    return up(np.sum(v, axis=axis) + 1e-12 * np.sum(np.abs(v), axis=axis))


# offset cells [k/64, (k+1)/64] and index -N..N: squared ranges of (i + x), exact dyadics
IDX = np.arange(-N, N + 1)
XL = np.arange(NX) / 64.0
XH = (np.arange(NX) + 1) / 64.0
_a = IDX[None, :] + XL[:, None]
_b = IDX[None, :] + XH[:, None]
SQLO = np.where(IDX[None, :] >= 0, _a * _a, _b * _b)   # shape (NX, 2N+1), exact
SQHI = np.where(IDX[None, :] >= 0, _b * _b, _a * _a)

# bins of the perpendicular squared distance s' of a row (dyadic edges, exact)
EDGES = np.concatenate([np.arange(0, 1024) / 256.0,          # [0,4)   step 1/256
                        4 + np.arange(0, 256) / 16.0,         # [4,20)  step 1/16
                        20 + np.arange(0, 472) / 2.0,         # [20,256) step 1/2
                        [256.0]])                             # [256, inf)
EDGES_HI = np.concatenate([EDGES[1:], [np.inf]])


def ptable(aL, aH):
    """Psuf[b] bounds sum_{|i|<=N} w(a (i+x)^2 + s') for every a in [aL,aH], every
    offset x, every s' >= EDGES[b], subject to all arguments >= 0.72."""
    lo = dn(dn(aL * SQLO)[None, :, :] + EDGES[:, None, None])
    hi = up(up(aH * SQHI)[None, :, :] + EDGES_HI[:, None, None])
    rows = ssum(tb(lo, hi), axis=2)          # (bins, NX)
    pbin = rows.max(axis=1)
    return np.maximum.accumulate(pbin[::-1])[::-1]


def mdn(x, *f):
    """lower bound of the product x * f1 * f2 * ..., x >= 0, rounding down at every step"""
    for g in f:
        x = dn(x * g)
    return x


def mup(x, *f):
    for g in f:
        x = up(x * g)
    return x


def P(ps, s):
    # s is a lower bound for a squared distance >= 0; clamp so that a rounded-down
    # zero (-5e-324) is not sent to index -1 (the last bin)
    s = np.maximum(s, 0.0)
    idx = np.searchsorted(EDGES, s, side='right') - 1
    return ps[idx]


def Q(ps, D, s):
    """bounds the retained sum over a layer at squared height >= s whose rows have
    squared spacing >= D, with arbitrary row offsets and arbitrary layer offset."""
    s = np.asarray(s, dtype=float)
    arg = dn(s[..., None, None] + dn(D * SQLO))     # (..., NX, 2N+1)
    return ssum(P(ps, arg), axis=-1).max(axis=-1)


def tail(m):
    """per sublattice: sum_{n>N} (24n^2+2) * 2 / (m^3 (n-1/2)^6) <= (2/m^3) int_{N}^inf"""
    Y = Fr(2 * N - 1, 2)
    I = 8 / Y**3 + 6 / Y**4 + Fr(8, 5) / Y**5
    return fup(2 * I / Fr(m)**3)


def chain_half(aL, aH):
    i = np.arange(1, N + 1, dtype=float)
    return ssum(tb(mdn(aL, i, i), mup(aH, i, i)), axis=0)


def wide_cell(aL, aH, b0):
    ps = ptable(aL, aH)
    D = max(dn(fdn(b0) - aH * 0.25), dn(0.75 * aL))
    E = dn(0.75 * D)
    j = np.arange(1, N + 1, dtype=float)
    ch = chain_half(aL, aH)
    rows = ssum(P(ps, mdn(D, j, j)), axis=0)
    lay = ssum(Q(ps, D, mdn(E, j, j)), axis=0)
    cos = ssum(Q(ps, D, dn(E * SQLO)), axis=-1).max()    # layer offsets z cells
    m = min(aL, D, E)
    tot = up(up(2 * up(up(ch + rows) + lay) + cos) + 2 * tail(m))
    return tot, dict(D=D, E=E, chain=ch, rows=rows, layers=lay, coset=cos, tail=tail(m))


def tall_cell(aL, aH, bL, bH, ps, h1):
    D = max(dn(bL - aH * 0.25), dn(0.75 * aL))
    h0sq = dn(S72 - up((aH + bH) * 0.25))
    h0 = dn(np.sqrt(max(0.0, h0sq)))
    c1 = fdn(h1)
    Z = dn(h0 + c1)
    Z2 = dn(Z * Z)
    i = np.arange(1, N + 1, dtype=float)
    ch = chain_half(aL, aH)
    row1 = up(2 * U(np.array([bL]))[0] +
              ssum(U(dn(bL + mdn(aL, i, i))) + U(dn(bL + mdn(aL, i, i + 1))), axis=0))
    j = np.arange(2, N + 1, dtype=float)
    rows = ssum(P(ps, mdn(D, j, j)), axis=0)
    lay = ssum(Q(ps, D, mdn(Z2, i, i)), axis=0)
    k = np.arange(0, N + 1, dtype=float)
    hpos = dn(dn(k * Z) + h0)                     # coset layers above: kH + h
    hneg = dn(dn((i - 1) * Z) + c1)               # below: (|k|-1)H + h'
    hts = np.concatenate([hpos, hneg])
    cos = ssum(Q(ps, D, dn(hts * hts)), axis=0)
    m = min(aL, D, Z2)
    tot = up(up(2 * up(up(up(ch + row1) + rows) + lay) + cos) + 2 * tail(m))
    return tot, dict(D=D, h0=h0, Z=Z, chain=ch, row1=row1, rows=rows, layers=lay,
                     coset=cos, tail=tail(m))


THR = 17.22
A_EDGES = [Fr(23, 32) + Fr(k, 128) for k in range(0, 165)]    # 0.71875 .. 2.0


def run_wide(b0, quiet):
    cells = [(fdn(A_EDGES[k]), fup(A_EDGES[k + 1])) for k in range(len(A_EDGES) - 1)]
    cells.append((2.0, np.inf))
    worst = (-1, None)
    bad = 0
    for aL, aH in cells:
        tot, info = wide_cell(aL, aH, b0)
        if not tot < THR:
            bad += 1
        if tot > worst[0]:
            worst = (tot, (aL, aH, info))
        if not quiet:
            print(f"wide a=[{aL:.6f},{aH:.6f}] bound={tot:.8f}")
    print(f"WIDE b0={b0}: {len(cells)} cells, max bound {worst[0]:.8f} at a=[{worst[1][0]:.6f},"
          f"{worst[1][1]:.6f}] {fmt(worst[1][2])}; cells not below {THR}: {bad}")
    return bad == 0


def run_tall(h1, quiet):
    worst = (-1, None)
    bad = 0
    ncell = 0
    bedges = [Fr(23, 32) + Fr(k, 32) for k in range(0, 42)]      # 0.71875 .. 2.0
    for k in range(len(A_EDGES) - 1):
        aL, aH = fdn(A_EDGES[k]), fup(A_EDGES[k + 1])
        ps = ptable(aL, aH)
        for l in range(len(bedges) - 1):
            if bedges[l + 1] < A_EDGES[k]:
                continue                     # b >= a impossible
            bL, bH = fdn(max(bedges[l], A_EDGES[k])), fup(bedges[l + 1])
            tot, info = tall_cell(aL, aH, bL, bH, ps, h1)
            ncell += 1
            if not tot < THR:
                bad += 1
            if tot > worst[0]:
                worst = (tot, (aL, aH, bL, bH, info))
        if not quiet:
            print(f"tall a=[{aL:.6f},{aH:.6f}] running max {worst[0]:.8f}", flush=True)
    w = worst[1]
    print(f"TALL h1={h1}: {ncell} cells, max bound {worst[0]:.8f} at a=[{w[0]:.6f},{w[1]:.6f}] "
          f"b=[{w[2]:.6f},{w[3]:.6f}] {fmt(w[4])}; cells not below {THR}: {bad}")
    return bad == 0


def fmt(d):
    return "(" + ", ".join(f"{k}={float(v):.6f}" for k, v in d.items()) + ")"


if __name__ == "__main__":
    args = sys.argv[1:]
    mode = args[0] if args else "both"
    b0 = Fr(195, 100)
    h1 = Fr(130, 100)
    if "--b0" in args:
        b0 = Fr(args[args.index("--b0") + 1])
    if "--h1" in args:
        h1 = Fr(args[args.index("--h1") + 1])
    quiet = "--quiet" in args
    ok = True
    if mode in ("wide", "both"):
        ok &= run_wide(b0, quiet)
    if mode in ("tall", "both"):
        ok &= run_tall(h1, quiet)
    print("RESULT:", "ALL CELLS BELOW 17.22" if ok else "FAILED")
