#!/usr/bin/env python3
"""Exact-rational recomputation of single cells of compact.py (same bounds, no
floating point).  Every w value is rounded up to a multiple of 2^-60, so the
result is a rigorous upper bound that should sit just below the float result.

usage:  python3 compact_exact.py wide K        (a in [A_EDGES[K], A_EDGES[K+1]])
        python3 compact_exact.py tall K L      (b-cell L as in compact.py)
"""
import sys
from bisect import bisect_right
from fractions import Fraction as Fr
from math import isqrt

N = 12
NX = 32
SIG = Fr(72, 100)
ONE = Fr(1)
SC = 2**60


def wexact_up(y):
    """w(y) rounded up to the grid 2^-60, y a positive Fraction"""
    v = 2 / y**3 - 1 / y**6
    return Fr(-((-v.numerator * SC) // v.denominator), SC)


_cache = {}


def wup(y):
    r = _cache.get(y)
    if r is None:
        r = wexact_up(y)
        _cache[y] = r
    return r


def tb(lo, hi):
    """hi may be None (= +inf)"""
    if hi is not None and hi < 1:
        return wup(max(hi, SIG))
    if lo > 1:
        return wup(lo)
    return ONE


IDX = range(-N, N + 1)
XL = [Fr(k, 64) for k in range(NX)]
XH = [Fr(k + 1, 64) for k in range(NX)]


def sqr(i, x0, x1):
    a, b = i + x0, i + x1
    return (a * a, b * b) if i >= 0 else (b * b, a * a)


SQ = [[sqr(i, XL[c], XH[c]) for i in IDX] for c in range(NX)]
EDGES = ([Fr(k, 256) for k in range(1024)] + [4 + Fr(k, 16) for k in range(256)]
         + [20 + Fr(k, 2) for k in range(472)] + [Fr(256)])
EDGES_HI = EDGES[1:] + [None]


def ptable(aL, aH):
    pbin = []
    for b, sL in enumerate(EDGES):
        sH = EDGES_HI[b]
        best = None
        for c in range(NX):
            tot = Fr(0)
            for lo2, hi2 in SQ[c]:
                lo = aL * lo2 + sL
                hi = None if (aH is None or sH is None) else aH * hi2 + sH
                tot += tb(lo, hi)
            if best is None or tot > best:
                best = tot
        pbin.append(best)
    suf = pbin[:]
    for b in range(len(suf) - 2, -1, -1):
        suf[b] = max(suf[b], suf[b + 1])
    return suf


def P(ps, s):
    return ps[bisect_right(EDGES, s) - 1]


def Q(ps, D, s):
    best = None
    for c in range(NX):
        tot = sum(P(ps, s + D * lo2) for lo2, _ in SQ[c])
        if best is None or tot > best:
            best = tot
    return best


def tail(m):
    Y = Fr(2 * N - 1, 2)
    I = 8 / Y**3 + 6 / Y**4 + Fr(8, 5) / Y**5
    return 2 * I / m**3


def chain_half(aL, aH):
    return sum(tb(aL * i * i, None if aH is None else aH * i * i) for i in range(1, N + 1))


def U(lo):
    return tb(lo, None)


A_EDGES = [Fr(23, 32) + Fr(k, 128) for k in range(0, 165)]


def wide(K):
    if K == len(A_EDGES) - 1:
        aL, aH = Fr(2), None
    else:
        aL, aH = A_EDGES[K], A_EDGES[K + 1]
    ps = ptable(aL, aH)
    D = 3 * aL / 4 if aH is None else max(Fr(195, 100) - aH / 4, 3 * aL / 4)
    E = 3 * D / 4
    ch = chain_half(aL, aH)
    rows = sum(P(ps, D * j * j) for j in range(1, N + 1))
    lay = sum(Q(ps, D, E * j * j) for j in range(1, N + 1))
    cos = max(sum(Q(ps, D, E * lo2) for lo2, _ in SQ[c]) for c in range(NX))
    m = min(aL, D, E)
    tot = 2 * (ch + rows + lay) + cos + 2 * tail(m)
    return aL, aH, tot, dict(chain=ch, rows=rows, layers=lay, coset=cos, tail=tail(m))


def sqrt_dn(q):
    """rational lower bound for sqrt(q), q >= 0, to 2^-40"""
    S = 2**40
    return Fr(isqrt((q.numerator * S * S) // q.denominator), S)


def tall(K, L):
    aL, aH = A_EDGES[K], A_EDGES[K + 1]
    bedges = [Fr(23, 32) + Fr(k, 32) for k in range(0, 42)]
    bL, bH = max(bedges[L], aL), bedges[L + 1]
    ps = ptable(aL, aH)
    D = max(bL - aH / 4, 3 * aL / 4)
    h0 = sqrt_dn(max(Fr(0), SIG - (aH + bH) / 4))
    c1 = Fr(130, 100)
    Z = h0 + c1
    ch = chain_half(aL, aH)
    row1 = 2 * U(bL) + sum(U(bL + aL * i * i) + U(bL + aL * i * (i + 1)) for i in range(1, N + 1))
    rows = sum(P(ps, D * j * j) for j in range(2, N + 1))
    lay = sum(Q(ps, D, Z * Z * i * i) for i in range(1, N + 1))
    hts = [k * Z + h0 for k in range(0, N + 1)] + [(i - 1) * Z + c1 for i in range(1, N + 1)]
    cos = sum(Q(ps, D, h * h) for h in hts)
    m = min(aL, D, Z * Z)
    tot = 2 * (ch + row1 + rows + lay) + cos + 2 * tail(m)
    return aL, aH, bL, bH, tot, dict(chain=ch, row1=row1, rows=rows, layers=lay, coset=cos,
                                     tail=tail(m))


if __name__ == "__main__":
    if sys.argv[1] == "wide":
        aL, aH, tot, info = wide(int(sys.argv[2]))
        print(f"EXACT wide a=[{aL},{aH}] bound={float(tot):.10f} below 17.22: {tot < Fr(1722, 100)}")
    else:
        aL, aH, bL, bH, tot, info = tall(int(sys.argv[2]), int(sys.argv[3]))
        print(f"EXACT tall a=[{aL},{aH}] b=[{bL},{bH}] bound={float(tot):.10f} "
              f"below 17.22: {tot < Fr(1722, 100)}")
    print("  " + ", ".join(f"{k}={float(v):.10f}" for k, v in info.items()))
