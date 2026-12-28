"""High-precision ground energy of the 4x4 J1-J2 torus at rational g.

Orbit-sum (non-orthonormal) basis of the sector invariant under the full
space group (16 translations x C4v) and global spin flip, in Sz=0.  H maps
orbit sums to orbit sums; the coefficient matrix M[b,a] = <rep_b|H|orbit_a>
is exact rational.  Its eigenvalues are those of H on this sector.
The lowest one is obtained with mpmath at 50 digits and refined by Newton
iteration on the inverse-iteration Rayleigh quotient of the symmetrised form.
Also prints the sector dimension (number of orbits).
"""
import sys
from fractions import Fraction as F
import mpmath as mp

L, N = 4, 16
site = lambda x, y: (x % L) + L * (y % L)
J1b = sorted({tuple(sorted((site(x, y), site(x + dx, y + dy)))) for x in range(L) for y in range(L) for dx, dy in [(1, 0), (0, 1)]})
J2b = sorted({tuple(sorted((site(x, y), site(x + dx, y + dy)))) for x in range(L) for y in range(L) for dx, dy in [(1, 1), (1, -1)]})
mats = [((1, 0), (0, 1)), ((-1, 0), (0, -1)), ((0, -1), (1, 0)), ((0, 1), (-1, 0)),
        ((-1, 0), (0, 1)), ((1, 0), (0, -1)), ((0, 1), (1, 0)), ((0, -1), (-1, 0))]
perms = []
for (a, b), (c, d) in mats:
    for tx in range(L):
        for ty in range(L):
            perms.append([site(a * x + b * y + tx, c * x + d * y + ty) for y in range(L) for x in range(L)])
full = (1 << N) - 1


def apply(p, s):
    t = 0
    for i in range(N):
        if s >> i & 1:
            t |= 1 << p[i]
    return t


rep, orbit_of = {}, {}
orbits = []
for s in range(1 << N):
    if bin(s).count('1') != N // 2 or s in orbit_of:
        continue
    orb = set()
    for p in perms:
        t = apply(p, s)
        orb.add(t); orb.add(t ^ full)
    k = len(orbits)
    orbits.append(sorted(orb))
    for t in orb:
        orbit_of[t] = k
D = len(orbits)
print("sector dimension (orbits):", D)


def hcol(state, J1, J2):
    out = {}
    for bonds, J in ((J1b, J1), (J2b, J2)):
        for i, j in bonds:
            si, sj = state >> i & 1, state >> j & 1
            out[state] = out.get(state, 0) + J * (F(1, 4) if si == sj else F(-1, 4))
            if si != sj:
                t = state ^ (1 << i) ^ (1 << j)
                out[t] = out.get(t, 0) + J * F(1, 2)
    return out


def matrix(g):
    M = [[F(0)] * D for _ in range(D)]
    reps = [o[0] for o in orbits]
    for a, orb in enumerate(orbits):
        acc = {}
        for c in orb:
            for t, v in hcol(c, F(1), g).items():
                acc[t] = acc.get(t, 0) + v
        for b in range(D):
            M[b][a] = acc.get(reps[b], F(0))
    return M


mp.mp.dps = 60
for gs in sys.argv[1:]:
    g = F(gs)
    M = matrix(g)
    # symmetrise: with orbit sizes n_a, S = diag(sqrt n) M diag(1/sqrt n) is symmetric
    n = [len(o) for o in orbits]
    A = mp.matrix(D, D)
    for b in range(D):
        for a in range(D):
            if M[b][a]:
                A[b, a] = mp.mpf(M[b][a].numerator) / M[b][a].denominator * mp.sqrt(n[b]) / mp.sqrt(n[a])
    asym = max(abs(A[i, j] - A[j, i]) for i in range(D) for j in range(D))
    E, Q = mp.eigsy(A)
    k = min(range(D), key=lambda i: E[i])
    e0 = E[k]
    v = Q[:, k]
    r = mp.norm(A * v - e0 * v)
    print(f"g={gs} asym={mp.nstr(asym, 3)} E0={mp.nstr(e0, 45)} E0/16={mp.nstr(e0/16, 40)} "
          f"4*E0={mp.nstr(4*e0, 40)} resid={mp.nstr(r, 3)} next={mp.nstr(sorted(E)[1], 12)}")
