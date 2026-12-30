"""Layer structure of FCC written as an N-atom-per-cell crystal, N = 2, 3 (exact integers).

FCC = Z b1 + Z b2 + Z b3, b1=(0,1,1), b2=(1,0,1), b3=(1,1,0): nearest-neighbour
distance sqrt 2 in these units; all lengths below are printed in nearest-neighbour units.
An N-atom cell description (N prime) is an index-N sublattice Lam = ker(phi),
phi(c) = l.c mod N for FCC coordinates c, with cosets 0, g, ..., (N-1)g.
There are N^2+N+1 such sublattices.  Following Bai, u = a shortest vector of Lam,
v = a shortest vector of Lam independent of u, P = Zu+Zv, n = u x v.  The layer of a
point x is n.x; the layer spacing is H = gcd{n.x : x in Lam}/|n| and the coset heights
mod H give the gaps h_j.  Also printed: the minimal area per point over all lattice planes
of Lam among pairs of short vectors (|c|_inf <= 4): a finite check of the paper argument
in the record that no lattice plane of Lam has spacing H > 1.5 for the (1 x sqrt2) cases.
"""
import itertools
from math import gcd, sqrt

B = [(0, 1, 1), (1, 0, 1), (1, 1, 0)]
def comb(c): return tuple(sum(c[i] * B[i][k] for i in range(3)) for k in range(3))
def dot(x, y): return sum(i * j for i, j in zip(x, y))
def cross(x, y): return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])

R = 4
coefs = [c for c in itertools.product(range(-R, R + 1), repeat=3) if any(c)]
COVOL_FCC = 2                      # |det B| = 2 in these units
for N in (2, 3):
    ls = []
    for l in itertools.product(range(N), repeat=3):
        if any(l) and not any(all((k * a - b) % N == 0 for a, b in zip(l, m)) for m in ls for k in range(1, N)):
            ls.append(l)
    print(f"N={N}: {len(ls)} index-{N} sublattices of FCC")
    small = 0
    for l in ls:
        lam = [comb(c) for c in coefs if dot(l, c) % N == 0]
        lam.sort(key=lambda x: dot(x, x))
        u = lam[0]
        v = next(x for x in lam if any(cross(u, x)))
        n = cross(u, v)
        Hn = 0
        for x in lam:
            Hn = gcd(Hn, abs(dot(n, x)))
        g = comb(next(c for c in [(1, 0, 0), (0, 1, 0), (0, 0, 1)] if dot(l, c) % N))
        hts = sorted((k * dot(n, g)) % Hn for k in range(N))
        gaps = [hts[i + 1] - hts[i] for i in range(N - 1)] + [Hn - hts[-1] + hts[0]]
        gaps_nn = [gp / sqrt(dot(n, n)) / sqrt(2) for gp in gaps]   # height = n.x/|n|, nn = sqrt 2
        # finite check (not a proof): smallest |x cross y| over short vector pairs of Lam
        short = lam[:400]
        amin2 = min(dot(cross(x, y), cross(x, y)) for x in short[:120] for y in short if any(cross(x, y)))
        Hmax = (N * COVOL_FCC / sqrt(amin2)) / sqrt(2)
        if min(gaps_nn) < 0.54 / 0.971230848:
            small += 1
        print(f"  phi={l}: |u|^2={dot(u,u)/2:g} |v|^2={dot(v,v)/2:g} u.v={dot(u,v)/2:g}  H={Hn/sqrt(dot(n,n))/sqrt(2):.6f}"
              f"  gaps={[round(x, 6) for x in gaps_nn]}  largest H among checked planes={Hmax:.6f}")
    print(f"  descriptions with a gap < 0.54 at FCC reference scale nn = 0.971230848 (156d; optimum ~0.971234): {small}")
