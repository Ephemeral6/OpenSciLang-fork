"""Sector dimensions by Burnside / character projection (exact integers).

Basis: Sz=0 product states of N=L*L spins-1/2 on the LxL torus.  A site
permutation p maps product states to product states, so tr(p) = number of
Sz=0 configurations constant on every cycle of p = [x^(N/2)] prod_c (1+x^len c).
For p composed with global spin flip, a fixed configuration must alternate
along each cycle: tr = 2^{#cycles} if every cycle has even length, else 0.
dim(sector) = (1/|G|) sum_g chi(g)* tr(g).
"""
from fractions import Fraction
from math import comb


def cycles(perm):
    seen, out = [False] * len(perm), []
    for s in range(len(perm)):
        if not seen[s]:
            n, t = 0, s
            while not seen[t]:
                seen[t] = True; t = perm[t]; n += 1
            out.append(n)
    return out


def tr_perm(cl, up):
    poly = [1] + [0] * up
    for c in cl:
        new = poly[:]
        for k in range(up + 1 - c):
            new[k + c] += poly[k]
        poly = new
    return poly[up]


def tr_flip(cl):
    return 2 ** len(cl) if all(c % 2 == 0 for c in cl) else 0


def square_dims(L):
    N = L * L
    pts = [(x, y) for y in range(L) for x in range(L)]
    # point group C4v about the origin: (x,y) -> M (x,y); diag = swaps x<->y up to signs
    mats = [((1, 0), (0, 1)), ((-1, 0), (0, -1)), ((0, -1), (1, 0)), ((0, 1), (-1, 0)),
            ((-1, 0), (0, 1)), ((1, 0), (0, -1)), ((0, 1), (1, 0)), ((0, -1), (-1, 0))]
    # character of the B-type irrep: +1 for E, C2, sigma_x, sigma_y; -1 for C4, C4^3, sigma_d, sigma_d'
    chiB = [1, 1, -1, -1, 1, 1, -1, -1]
    tot = {'A1': Fraction(0), 'B1': Fraction(0)}
    for (a, b), (c, d) in mats:
        k = mats.index(((a, b), (c, d)))
        for tx in range(L):
            for ty in range(L):
                perm = []
                for (x, y) in pts:
                    X, Y = (a * x + b * y + tx) % L, (c * x + d * y + ty) % L
                    perm.append(X + L * Y)
                cl = cycles(perm)
                t = tr_perm(cl, N // 2) + tr_flip(cl)  # spin-flip even
                tot['A1'] += t
                tot['B1'] += chiB[k] * t
    G = 8 * N * 2
    return {k: v / G for k, v in tot.items()}


def abelian_dims(d, N=36):
    # regular action of Z_d x Z_{N/d} on itself: element of order k -> N/k cycles of length k
    e = N // d
    from math import gcd
    tot = Fraction(0)
    for a in range(d):
        for b in range(e):
            k1 = d // gcd(a, d); k2 = e // gcd(b, e)
            k = k1 * k2 // gcd(k1, k2)
            cl = [k] * (N // k)
            tot += tr_perm(cl, N // 2) + tr_flip(cl)
    return tot / (2 * N)


for L in (4, 6):
    r = square_dims(L)
    print(f"L={L}: Sz=0 dim {comb(L*L, L*L//2)}; K=0 flip-even C4v: A1={r['A1']} B1={r['B1']} sum={r['A1']+r['B1']}")
for d in (1, 2, 3, 6):
    print(f"N=36 Z_{d} x Z_{36//d}: K=0 flip-even dim = {abelian_dims(d)}")
print(f"N=16 Z_4 x Z_4: K=0 flip-even dim = {abelian_dims(4, 16)}")
