#!/usr/bin/env python3
"""Second arithmetic for single boxes of compact3.py: the same bound
recomputed with python-flint Arb balls (no float rounding argument needed).
Lower ends of squared distances use ball lower endpoints, w is evaluated as
a ball and its upper endpoint is used, sums are ball sums, tails are balls.
Usage:
  python3 recheck_arb.py wide B0 alo ahi
  python3 recheck_arb.py tall H1 alo ahi blo bhi mlo mhi
(box endpoints as exact decimals or fractions, e.g. 57/64)
"""
import sys
from fractions import Fraction as F
from bisect import bisect_right
from flint import arb, ctx, fmpq

ctx.prec = 120
S0 = arb(147) / 200
ONE = arb(1)
NX, I = 32, 12
EDGES = ([F(k, 256) for k in range(0, 1024)] + [4 + F(k, 16) for k in range(256)]
         + [20 + F(k, 2) for k in range(472)] + [F(256)])
NB = len(EDGES)
EF = [float(e) for e in EDGES]           # dyadic, exact in binary64
PI = arb.pi()


def AF(x):
    return arb(fmpq(x.numerator, x.denominator))


def up(x):
    return x.upper()


def lo(x):
    return x.lower()


def pmax(x, y):
    """max of two exact (zero-radius) arbs"""
    return x if x > y else y


def wmax(slo, shi):
    """sup of w over [max(slo,S0), shi]; shi None = infinity; returns arb
    upper bound or None if empty."""
    l2 = pmax(lo(slo), lo(S0))            # exact point <= max(s, 147/200)
    if shi is not None and up(shi) < l2:
        return None
    def w(t):
        t3 = t * t * t
        return up(2 / t3 - 1 / (t3 * t3))
    if shi is not None and up(shi) <= 1:
        return w(arb(up(shi)))
    if lo(l2) >= 1:
        return w(arb(lo(l2)))
    return arb(1)


def offsets(n):
    out = []
    for c in range(NX):
        xl, xh = F(c, 2 * NX), F(c + 1, 2 * NX)
        row = []
        for i in range(-n, n + 1):
            row.append((i + xl, i + xh) if i >= 0 else (-i - xh, -i - xl))
        out.append(row)
    return out


OFF = offsets(12)


def look(tab, t):
    """tab value for a lower bound t (arb): bin with edge <= lower(t)."""
    v = float(lo(t))                     # nearest double of the lower end
    k = bisect_right(EF, v) - 1
    while k > 0 and not (arb(EF[k]) <= lo(t)):
        k -= 1
    return tab[max(0, min(k, NB - 1))]


def suffix(vals):
    out, cur = [None] * len(vals), None
    for k in range(len(vals) - 1, -1, -1):
        v = vals[k]
        if v is not None and (cur is None or up(v) > up(cur)):
            cur = arb(up(v))
        out[k] = cur
    return out


def row_tail(alo):
    return 4 / (alo ** 3) / (5 * (arb(I) - arb(1) / 2) ** 5)


def build_P(alo, ahi):
    raw = []
    for k in range(NB):
        blo = AF(EDGES[k])
        bhi = AF(EDGES[k + 1]) if k + 1 < NB else None
        best = None
        for c in range(NX):
            tot = arb(0)
            for (ml, mh) in OFF[c]:
                slo = blo + alo * AF(ml) ** 2
                shi = None if (bhi is None or ahi is None) else bhi + ahi * AF(mh) ** 2
                t = wmax(slo, shi)
                if t is None:
                    tot = None; break
                tot += t
            if tot is None:
                continue
            tot += row_tail(alo)
            if best is None or up(tot) > up(best):
                best = tot
        raw.append(best)
    return suffix(raw), raw


class RangeMax:
    """exact max of raw[l..r] (None = infeasible bin)."""
    def __init__(self, raw):
        def mx(x, y):
            if x is None:
                return y
            if y is None:
                return x
            return x if up(x) >= up(y) else y
        self.mx = mx
        self.t = [list(raw)]
        k = 1
        while 2 * k <= len(raw):
            p = self.t[-1]
            self.t.append([mx(p[i], p[i + k]) for i in range(len(p) - k)])
            k *= 2

    def __call__(self, l, r):
        L = (r - l + 1).bit_length() - 1
        return self.mx(self.t[L][l], self.t[L][r - (1 << L) + 1])


def bin_of(t):
    """bin index with edge <= lower(t)."""
    v = float(lo(t))
    k = bisect_right(EF, v) - 1
    while k > 0 and not (arb(EF[k]) <= lo(t)):
        k -= 1
    return max(0, min(k, NB - 1))


def bin_of_up(t):
    """bin index containing upper(t) (t finite)."""
    v = float(up(t))
    k = bisect_right(EF, v) - 1
    while k < NB - 1 and arb(EF[k + 1]) <= up(t):
        k += 1
    while k > 0 and arb(EF[k]) > up(t):
        k -= 1
    return max(0, min(k, NB - 1))


def layer_int(rm, alo, Dlo, Dhi, Llo, Lhi):
    """height-interval layer bound (Lhi None = infinity); None if infeasible."""
    best = None
    for c in range(NX):
        tot = arb(0)
        for (ml, mh) in OFF[c]:
            l = bin_of(Llo + Dlo * AF(ml) ** 2)
            r = NB - 1 if Lhi is None else max(l, bin_of_up(Lhi + Dhi * AF(mh) ** 2))
            v = rm(l, r)
            if v is None:
                tot = None; break
            tot += v
        if tot is None:
            continue
        tot += tail_Q(alo, Dlo)
        if best is None or up(tot) > up(best):
            best = tot
    return best


def tail_Q(alo, D):
    n = arb(12) - arb(1) / 2
    return 2 * (2 / D ** 3 / (5 * n ** 5) + 3 * PI / (4 * alo.sqrt()) / D ** arb(2.5) / (4 * n ** 4))


def Qcoef(alo, D):
    return 3 * PI / 4 * (1 / alo.sqrt() + 1 / D.sqrt()), PI / (alo * D).sqrt()


def tail_C(alo, D, E):
    c1, c2 = Qcoef(alo, D)
    n = arb(12) - arb(1) / 2
    return 2 * (2 / E ** 3 / (5 * n ** 5) + c1 / E ** arb(2.5) / (4 * n ** 4) + c2 / E ** 2 / (3 * n ** 3))


def build_Q(P, alo, D):
    raw = []
    for k in range(NB):
        blo = AF(EDGES[k])
        best = None
        for c in range(NX):
            tot = arb(0)
            for (ml, mh) in OFF[c]:
                tot += look(P, blo + D * AF(ml) ** 2)
            tot += tail_Q(alo, D)
            if best is None or up(tot) > up(best):
                best = tot
        raw.append(best)
    return suffix(raw)


def origin_row(alo, ahi):
    tot = arb(0)
    for i in range(1, I + 1):
        tot += wmax(alo * i * i, None if ahi is None else ahi * i * i)
    return 2 * tot + row_tail(alo)


def wide(B0, alo, ahi):
    P, _ = build_P(alo, ahi)
    D = lo(3 * alo / 4)
    if ahi is not None:
        D = pmax(lo(B0 - ahi / 4), D)
    E = lo(3 * D / 4)
    Q = build_Q(P, alo, D)
    own = origin_row(alo, ahi) + tail_Q(alo, D) + tail_C(alo, D, E)
    for j in range(1, 13):
        own += 2 * look(P, D * j * j) + 2 * look(Q, E * j * j)
    best = None
    for c in range(NX):
        tot = arb(0)
        for (ml, mh) in OFF[c]:
            tot += look(Q, E * AF(ml) ** 2)
        if best is None or up(tot) > up(best):
            best = tot
    cos = best + tail_C(alo, D, E)
    return own + 2 * cos, own, cos


def tall(H1, alo, ahi, blo, bhi, mlo, mhi):
    P, raw = build_P(alo, ahi)
    rm = RangeMax(raw)
    D = pmax(lo(blo - mhi * mhi / alo), lo(3 * alo / 4))
    Q = build_Q(P, alo, D)
    r2 = up((ahi + bhi) / 4)
    den = alo * blo - mhi * mhi
    rc = r2
    if lo(den) > 0:
        r1 = up(ahi * bhi * (ahi + bhi - 2 * mlo) / (4 * den))
        rc = r1 if r1 < r2 else r2
    g = lo(S0 - rc)
    g0 = lo(g.sqrt()) if g > 0 else arb(0)
    sideP = 2 * look(P, D)
    tot = 2 * (wmax(blo, None))
    for n in range(1, I + 1):
        tot += wmax(blo + alo * n * n, None) + wmax(blo + alo * n * (n + 1), None)
    sideU = 2 * (tot + row_tail(alo))
    side = sideP if up(sideP) < up(sideU) else sideU
    own = origin_row(alo, ahi) + side + tail_Q(alo, D)
    for j in range(2, 13):
        own += 2 * look(P, D * j * j)
    lay = arb(0)
    NMAX = 60
    for i in range(3):
        for nn in range(1, NMAX + 1):
            c = sum(1 for m in range(i, i + nn) if m % 3 == 2)
            if c == 0:
                continue
            lb = c * H1 + (nn - c) * g0
            lay += look(Q, lb * lb)
    # windows h1, h2, h1 + h2 with h1, h2 on the gap grid
    Dhi = up(bhi - mlo * mlo / ahi)
    cells = []
    for k in range(65):
        gl = AF(F(k, 32))
        gh = AF(F(k + 1, 32)) if k < 64 else None
        gl = pmax(gl, g0)
        if gh is not None and gl > gh:
            cells.append(None)
        else:
            cells.append((gl, gh))
    cache = {}
    def qint(gl, gh):
        key = (gl.str(30), None if gh is None else gh.str(30))
        if key not in cache:
            cache[key] = layer_int(rm, alo, D, Dhi, gl * gl, None if gh is None else gh * gh)
        return cache[key]
    q1 = [None if cl is None else qint(*cl) for cl in cells]
    best = None
    for i1, c1_ in enumerate(cells):
        if c1_ is None or q1[i1] is None:
            continue
        for i2, c2_ in enumerate(cells):
            if c2_ is None or q1[i2] is None:
                continue
            gh = None if (c1_[1] is None or c2_[1] is None) else c1_[1] + c2_[1]
            q2 = qint(c1_[0] + c2_[0], gh)
            if q2 is None:
                continue
            tot = q1[i1] + q1[i2] + q2
            if best is None or up(tot) > up(best):
                best = tot
    lay = 2 * (lay + best) / 3
    c1, c2 = Qcoef(alo, D)
    r, N2 = 3 / H1, arb(NMAX - 2)
    tail = 2 * (2 * r ** 6 / N2 ** 5 / 5 + c1 * r ** 5 / N2 ** 4 / 4 + c2 * r ** 4 / N2 ** 3 / 3)
    return own + lay + tail, own, lay


def A(s):
    return AF(F(s))


if __name__ == '__main__':
    case = sys.argv[1]
    if case == 'wide':
        B0, alo = A(sys.argv[2]), A(sys.argv[3])
        ahi = None if sys.argv[4] == 'inf' else A(sys.argv[4])
        W, own, cos = wide(B0, alo, ahi)
        print(f"wide B0={sys.argv[2]} a in [{sys.argv[3]}, {sys.argv[4]}]: "
              f"bound {up(W).str(12, radius=False)}  own {up(own).str(10, radius=False)}  "
              f"coset {up(cos).str(10, radius=False)}  below 17.22: {up(W) < 17.22}")
    else:
        H1 = A(sys.argv[2])
        vals = [A(x) for x in sys.argv[3:9]]
        W, own, lay = tall(H1, *vals)
        print(f"tall H1={sys.argv[2]} box {sys.argv[3:9]}: bound {up(W).str(12, radius=False)}  "
              f"own {up(own).str(10, radius=False)}  layers {up(lay).str(10, radius=False)}  "
              f"below 17.22: {up(W) < 17.22}")
