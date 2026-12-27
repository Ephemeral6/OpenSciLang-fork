"""Symmetry-sector dimensions of the Sz=0 space of L x L square tori by Burnside
(character) counting, in the plain spin-configuration basis (no fermion signs).
Spin flip F maps up<->down.  For a site permutation p:
  tr(p) on Sz=0   = #{0/1 colourings constant on cycles of p with N/2 ones}
  tr(F p) on Sz=0 = 2^{#cycles} if every cycle has even length, else 0.
Usage: python dims.py  (prints 4x4 and 6x6 tables)."""
from itertools import product
from math import comb


def cycles(p):
    seen, out = [False] * len(p), []
    for s in range(len(p)):
        if not seen[s]:
            n, t = 0, s
            while not seen[t]:
                seen[t] = True
                t = p[t]
                n += 1
            out.append(n)
    return out


def tr_plain(cyc, ones):
    poly = [1] + [0] * ones
    for l in cyc:
        new = poly[:]
        for k in range(ones - l, -1, -1):
            if poly[k]:
                new[k + l] += poly[k]
        poly = new
    return poly[ones]


def tr_flip(cyc):
    return 2 ** len(cyc) if all(l % 2 == 0 for l in cyc) else 0


def group(L, point):
    """Site permutations: translations composed with the chosen point operations
    about site 0.  point: list of 2x2 integer matrices."""
    N = L * L
    els = []
    for (a, b) in product(range(L), repeat=2):
        for M in point:
            p = []
            for i in range(N):
                x, y = i % L, i // L
                X = (M[0][0] * x + M[0][1] * y + a) % L
                Y = (M[1][0] * x + M[1][1] * y + b) % L
                p.append(X + L * Y)
            els.append(p)
    return els


def dim(L, point, chars=None, flip=True):
    """Dimension of the subspace on which translations act trivially, the point
    operations act by chars (default +1), and (optionally) F acts by +1."""
    N = L * L
    els = group(L, point)
    if chars is None:
        chars = [1] * len(point)
    tot = 0
    for n, p in enumerate(els):
        c = cycles(p)
        ch = chars[n % len(point)]
        tot += ch * tr_plain(c, N // 2)
        if flip:
            tot += ch * tr_flip(c)
    return tot // (len(els) * (2 if flip else 1)), tot % (len(els) * (2 if flip else 1))


I = ((1, 0), (0, 1))
MX = ((-1, 0), (0, 1))
MY = ((1, 0), (0, -1))
C2 = ((-1, 0), (0, -1))
SW = ((0, 1), (1, 0))
C4 = ((0, -1), (1, 0))
C4i = ((0, 1), (-1, 0))
ASW = ((0, -1), (-1, 0))
C4V = [I, MX, MY, C2, SW, C4, C4i, ASW]
# characters of A1 and B1 (B1: +1 on axis mirrors and C2, -1 on diagonal mirrors and C4)
A1 = [1] * 8
B1 = [1, 1, 1, 1, -1, -1, -1, -1]


def regular_dims(L1, L2):
    """K=0, F-even dimension for 36 sites with translation group Z_L1 x Z_L2
    acting regularly (cycle type of an element depends only on its order)."""
    from math import gcd
    N = L1 * L2
    tot = 0
    for a in range(L1):
        for b in range(L2):
            oa = L1 // gcd(a, L1)
            ob = L2 // gcd(b, L2)
            m = oa * ob // gcd(oa, ob)
            c = [m] * (N // m)
            tot += tr_plain(c, N // 2) + tr_flip(c)
    return tot // (2 * N), tot % (2 * N)


if __name__ == "__main__":
    for L in (4, 6):
        print(f"L={L}: Sz=0 total", comb(L * L, L * L // 2))
        print("  K=0, F-even:", dim(L, [I]))
        print("  K=0, no flip:", dim(L, [I], flip=False))
        print("  K=0, F-even, both axis mirrors even:", dim(L, [I, MX, MY, C2]))
        print("  A1 (C4v), F-even:", dim(L, C4V, A1), " B1, F-even:", dim(L, C4V, B1))
        print("  A1 (C4v), no flip:", dim(L, C4V, A1, flip=False), " B1, no flip:", dim(L, C4V, B1, flip=False))
    print("36-site regular translation groups, K=0, F-even:")
    for d in (1, 2, 3, 6):
        print(f"  Z_{d} x Z_{36//d}:", regular_dims(d, 36 // d))
