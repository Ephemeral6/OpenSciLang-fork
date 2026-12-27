"""Independent reconstruction of the flat equal-volume A15 (Weaire-Phelan) cells.

Reference data: cubic period 4, D sites 0 and (2,2,2) with weight 4c-5,
T sites the cyclic permutations of (+-1,0,2) with weight 0, c = 2^(1/3)
(Kusner-Sullivan weighted Voronoi construction). Combinatorics are found in
floating point; exact-ish values are recomputed by the callers.
Python 3.9+, standard library only.
"""
import itertools
import math

C = 2.0 ** (1.0 / 3.0)
SITES = [(0, 0, 0), (2, 2, 2), (1, 0, 2), (-1, 0, 2), (2, 1, 0), (2, -1, 0), (0, 2, 1), (0, 2, -1)]
TYPE = ["D", "D", "T", "T", "T", "T", "T", "T"]


def weight(s, c=C):
    return 4 * c - 5 if TYPE[s] == "D" else 0 * c


def site_of(q):
    """Return (site id, integer offset) with q = SITES[id] + 4*offset."""
    for i, p in enumerate(SITES):
        d = [q[k] - p[k] for k in range(3)]
        if all(x % 4 == 0 for x in d):
            return i, tuple(x // 4 for x in d)
    return None


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def solve3(A, b):
    (a, bb, cc), (d, e, f), (g, h, i) = A
    det = a * (e * i - f * h) - bb * (d * i - f * g) + cc * (d * h - e * g)
    x = (b[0] * (e * i - f * h) - bb * (b[1] * i - f * b[2]) + cc * (b[1] * h - e * b[2])) / det
    y = (a * (b[1] * i - f * b[2]) - b[0] * (d * i - f * g) + cc * (d * b[2] - b[1] * g)) / det
    z = (a * (e * b[2] - b[1] * h) - bb * (d * b[2] - b[1] * g) + b[0] * (d * h - e * g)) / det
    return (x, y, z), det


class Cell:
    """Cell of site s, local coordinates centred at the site."""

    def __init__(self, s):
        self.s = s
        p = SITES[s]
        cand = []
        for n in itertools.product(range(-2, 3), repeat=3):
            for t, q0 in enumerate(SITES):
                q = tuple(q0[k] + 4 * n[k] for k in range(3))
                r = tuple(q[k] - p[k] for k in range(3))
                if 0 < dot(r, r) <= 12:
                    cand.append((r, t))
        cand.sort()
        self.cand = cand
        faces = [(r, t) for r, t in cand if dot(r, r) <= 6]
        self.r = [r for r, _ in faces]
        self.nbr = [t for _, t in faces]
        self.h = [(dot(r, r) + weight(s) - weight(t)) / 2 for r, t in faces]
        nf = len(faces)
        verts = []
        for tri in itertools.combinations(range(nf), 3):
            A = [self.r[i] for i in tri]
            try:
                X, det = solve3(A, [self.h[i] for i in tri])
            except ZeroDivisionError:
                continue
            if abs(det) < 1e-9:
                continue
            if all(dot(self.r[j], X) <= self.h[j] + 1e-9 for j in range(nf)):
                verts.append((tri, X))
        self.tri = [t for t, _ in verts]
        self.X = [x for _, x in verts]
        # every vertex is simple (exactly three tight faces) and no farther site is tighter
        for X in self.X:
            tight = [j for j in range(nf) if abs(dot(self.r[j], X) - self.h[j]) < 1e-9]
            assert len(tight) == 3
            pw0 = dot(X, X) - weight(s)
            for r, t in cand:
                Y = [X[k] - r[k] for k in range(3)]
                assert dot(Y, Y) - weight(t) >= pw0 - 1e-9
        self.faces = []
        for f in range(nf):
            vs = [v for v, t in enumerate(self.tri) if f in t]
            n = self.r[f]
            cen = [sum(self.X[v][k] for v in vs) / len(vs) for k in range(3)]
            e1 = [self.X[vs[0]][k] - cen[k] for k in range(3)]
            e2 = cross(n, e1)
            ang = {v: math.atan2(dot([self.X[v][k] - cen[k] for k in range(3)], e2),
                                 dot([self.X[v][k] - cen[k] for k in range(3)], e1)) for v in vs}
            cyc = sorted(vs, key=lambda v: ang[v])
            B = [0.0, 0.0, 0.0]
            for j in range(len(cyc)):
                cr = cross(self.X[cyc[j]], self.X[cyc[(j + 1) % len(cyc)]])
                B = [B[k] + cr[k] / 2 for k in range(3)]
            assert dot(B, n) > 0
            self.faces.append(cyc)

    def vindex(self, X, tol=1e-7):
        for v, Y in enumerate(self.X):
            if max(abs(X[k] - Y[k]) for k in range(3)) < tol:
                return v
        raise KeyError(X)


def group():
    """Signed permutation matrices G with translation 0 (even) or (2,2,2) (odd)."""
    out = []
    for perm in itertools.permutations(range(3)):
        inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
        t = (0, 0, 0) if inv % 2 == 0 else (2, 2, 2)
        for sg in itertools.product((1, -1), repeat=3):
            def g(x, perm=perm, sg=sg, t=t):
                return tuple(sg[i] * x[perm[i]] + t[i] for i in range(3))
            out.append(g)
    for g in out:  # the group preserves sites and weights
        for s, p in enumerate(SITES):
            i, _ = site_of(g(p))
            assert TYPE[i] == TYPE[s]
    return out


# Seeds quoted from the record (local.md section 2): cell site, face r, ordered 5-tuple.
SEEDS = {"A": (0, (-2, -1, 0), (3, 1, 0, 2, 4)), "B": (2, (-1, -2, -1), (6, 0, 1, 7, 8))}


def copies(cells):
    """For every cell (all 8 sites), the signed images of both seeds that touch it."""
    G = group()
    out = {s: [] for s in range(8)}
    for name, (s0, r, seq) in SEEDS.items():
        c0 = cells[s0]
        f = c0.r.index(r)
        assert sorted(seq) == sorted(c0.faces[f])
        p = SITES[s0]
        pts = [tuple(p[k] + c0.X[v][k] for k in range(3)) for v in seq]
        q = tuple(p[k] + r[k] for k in range(3))
        for g in G:
            img = [g(x) for x in pts]
            for site, sign in ((g(p), 1), (g(q), -1)):
                s, off = site_of(site)
                loc = [tuple(x[k] - site[k] for k in range(3)) for x in img]
                idx = tuple(cells[s].vindex(x) for x in loc)
                out[s].append((name, sign, idx))
    return out


if __name__ == "__main__":
    cells = [Cell(s) for s in range(8)]
    for s in range(8):
        c = cells[s]
        print(s, TYPE[s], "faces", len(c.faces), "verts", len(c.X),
              "edges", sum(len(f) for f in c.faces) // 2)
    print("D face0", cells[0].r[0], cells[0].faces[0])
    print("T face1", cells[2].r[1], cells[2].faces[1])
    cp = copies(cells)
    for s in range(8):
        from collections import Counter
        print(s, Counter((n, sg) for n, sg, _ in cp[s]))
