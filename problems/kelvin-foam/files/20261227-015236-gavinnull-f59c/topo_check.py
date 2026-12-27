"""Cell topology and flux rank of the Weaire-Phelan period, independently.

Written for the OpenSciLang verification record (Claude Opus 5.5), CC BY 4.0.
NumPy + SciPy.  Builds the periodic Voronoi diagram of the A15 sites (the
flat-faced Weaire-Phelan combinatorics) from scratch, counts faces, corners,
edges and vertices per period 2Z^3, and checks exactly (integer minors) that
the cycles of the quotient cell graph generate the full lattice.  The latter
gives flux rank 7 at t = 0 and 8 at every t != 0, hence 8N - 1 on any
supercell of index N.  Usage: python3 -I topo_check.py
"""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd

import numpy as np
from scipy.spatial import Voronoi

H = F(1, 2)
SITES = [(0, 0, 0), (1, 1, 1), (H, 0, 1), (-H, 0, 1), (1, H, 0), (1, -H, 0),
         (0, 1, H), (0, 1, -H)]          # proof.md sec.2 labels 0..7, mod 2
DODECA = {0, 1}

pts, lab = [], []
for off in product((-1, 0, 1), repeat=3):
    for i, s in enumerate(SITES):
        pts.append([float(s[k]) + 2 * off[k] for k in range(3)])
        lab.append((i, off))
vor = Voronoi(np.array(pts))

faces, poly = [], Counter()
verts, edges = set(), set()


def key(x):
    y = np.mod(np.round(np.asarray(x) * 8).astype(int), 16)
    return tuple(int(v) for v in y)


ridges = []
for (a, b), rv in zip(vor.ridge_points, vor.ridge_vertices):
    ridges += [(a, b, rv), (b, a, rv)]
for a, b, rv in ridges:
    ia, oa = lab[a]
    ib, ob = lab[b]
    if oa != (0, 0, 0):
        continue
    assert -1 not in rv
    off = tuple(ob[k] - oa[k] for k in range(3))
    faces.append((ia, ib, off, len(rv)))
    V = [vor.vertices[v] for v in rv]
    for v in V:
        verts.add(key(v))
    for u, w in zip(V, V[1:] + V[:1]):
        edges.add(frozenset((key(u), key(w))))

deg = Counter(f[0] for f in faces)
assert all(deg[i] == (12 if i in DODECA else 14) for i in range(8)), deg
undirected = len(faces) // 2
kinds = Counter()
for ia, ib, off, n in faces:
    t = ("F1" if (ia in DODECA) != (ib in DODECA) else ("F2" if n == 5 else "F3"))
    kinds[(t, n)] += 1
kinds = {k: v // 2 for k, v in kinds.items()}
corners = sum(n for *_, n in faces) // 2
print("faces per period", undirected, "by type", kinds)
print("face corners", corners, " vertices", len(verts), " edges", len(edges))
assert undirected == 54 and kinds == {("F1", 5): 24, ("F2", 5): 24, ("F3", 6): 6}
assert corners == 276 and len(verts) == 46 and len(edges) == 92
assert len(verts) - len(edges) + undirected - 8 == 0          # Euler, 3-torus
# Vertices are tetrahedral (4 cells) and edges triple (3 faces): 4V = 2E... check
assert 4 * len(verts) == 2 * len(edges)

# Quotient graph voltages.  Spanning tree from cell 0.
adj = {i: [] for i in range(8)}
for ia, ib, off, _ in faces:
    adj[ia].append((ib, off))
pot = {0: (0, 0, 0)}
dq = deque([0])
while dq:
    i = dq.popleft()
    for j, off in adj[i]:
        if j not in pot:
            pot[j] = tuple(pot[i][k] + off[k] for k in range(3))
            dq.append(j)
assert len(pot) == 8
volt = set()
for ia, ib, off, _ in faces:
    v = tuple(pot[ia][k] + off[k] - pot[ib][k] for k in range(3))
    if any(v):
        volt.add(v)
volt = sorted(volt)
g = 0
for a, b, c in combinations(volt, 3):
    d = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
         + a[2] * (b[0] * c[1] - b[1] * c[0]))
    g = gcd(g, abs(d))
print("distinct cycle voltages", len(volt), " gcd of 3x3 minors", g)
assert g == 1        # cycles generate Z^3 (units of the period 2)


def twisted(t):
    L = np.zeros((8, 8), complex)
    for ia, ib, off, _ in faces:
        z = np.exp(1j * np.pi * np.dot(t, off))   # neighbour lies at translation 2*off
        L[ia, ia] += 1
        L[ia, ib] -= z
    return L


ranks = Counter()
for m in (2, 3, 4):
    for j in product(range(m), repeat=3):
        t = np.array(j) * 2.0 / m
        ev = np.linalg.eigvalsh(twisted(t))
        r = int(np.sum(ev > 1e-9))
        assert np.allclose(twisted(t), twisted(t).conj().T)
        assert r == (7 if not any(j) else 8), (m, j, ev[:2])
        ranks[(m, r)] += 1
    print(f"m={m}: twisted cell-graph rank 7 at origin, 8 at the other {m**3 - 1} phases;"
          f" supercell rank {8 * m**3 - 1}")
# Negative controls: (a) forget the lattice offsets (every face treated as
# internal) -> rank stays 7 at t = (0,0,1); (b) keep only voltages with zero
# z-component -> they no longer generate Z^3.
L = np.zeros((8, 8), complex)
for ia, ib, off, _ in faces:
    L[ia, ia] += 1
    L[ia, ib] -= 1
r_bad = int(np.sum(np.linalg.eigvalsh(L) > 1e-9))
assert r_bad == 7
flat = [v for v in volt if v[2] == 0]
g_bad = 0
for a, b, c in combinations(flat, 3):
    d = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
         + a[2] * (b[0] * c[1] - b[1] * c[0]))
    g_bad = gcd(g_bad, abs(d))
assert g_bad != 1
print("negative controls: offsets dropped -> rank", r_bad, "at t=(0,0,1);",
      "z-free voltages -> minor gcd", g_bad)
print("PASS: topology and flux rank")