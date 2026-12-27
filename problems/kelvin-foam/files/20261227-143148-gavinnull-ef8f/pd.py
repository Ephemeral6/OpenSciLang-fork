"""Periodic power (Laguerre) diagram by convex-polyhedron clipping.

Generic in the number type: works with float, fractions.Fraction (exact)
or mpmath.mpf.  Each cell starts as a cube around its site and is clipped
by the power bisector planes of nearby periodic images; every face keeps the
label (j, shift) of the neighbour that produced it, so faces never need to
be merged afterwards.
"""
from fractions import Fraction
import itertools


def sub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def add(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
def mul(a, s): return (a[0] * s, a[1] * s, a[2] * s)
def dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


class Poly:
    def __init__(self, verts, faces, labels):
        self.v = verts          # list of points
        self.f = faces          # list of vertex-index lists, CCW seen from outside
        self.lab = labels       # one label per face

    @staticmethod
    def cube(c, h):
        z = [add(c, (sx * h, sy * h, sz * h)) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
        # index = 4*ix + 2*iy + iz
        F = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]
        return Poly(z, F, ['box'] * 6)

    def clip(self, a, b, label, tol):
        """Keep the part with a.x <= b."""
        s = [dot(a, x) - b for x in self.v]
        if max(s) <= tol:
            return False
        sg = [0 if abs(t) <= tol else (1 if t > 0 else -1) for t in s]
        newv = list(self.v)
        cut = {}

        def cutv(u, w):
            key = (min(u, w), max(u, w))
            if key not in cut:
                t = s[u] / (s[u] - s[w])
                newv.append(add(self.v[u], mul(sub(self.v[w], self.v[u]), t)))
                cut[key] = len(newv) - 1
            return cut[key]

        nf, nl, capnext = [], [], {}
        for face, lab in zip(self.f, self.lab):
            out = []
            m = len(face)
            for k in range(m):
                u, w = face[k], face[(k + 1) % m]
                if sg[u] <= 0:
                    out.append(u)
                if sg[u] * sg[w] < 0:
                    out.append(cutv(u, w))
            if len(out) < 3:
                continue
            onp = lambda i: i >= len(self.v) or sg[i] == 0
            m = len(out)
            for k in range(m):
                u, w = out[k], out[(k + 1) % m]
                if onp(u) and onp(w):
                    capnext[w] = u     # cap traverses the shared edge reversed
            nf.append(out)
            nl.append(lab)
        if capnext:
            start = next(iter(capnext))
            cap = [start]
            while True:
                nxt = capnext[cap[-1]]
                if nxt == start:
                    break
                cap.append(nxt)
                if len(cap) > len(capnext):
                    raise RuntimeError('cap chain broken')
            if len(cap) != len(capnext):
                raise RuntimeError('cap not a single cycle')
            if len(cap) >= 3:
                nf.append(cap)
                nl.append(label)
        used = sorted({i for fc in nf for i in fc})
        remap = {o: n for n, o in enumerate(used)}
        self.v = [newv[i] for i in used]
        self.f = [[remap[i] for i in fc] for fc in nf]
        self.lab = nl
        return True

    def area_vec(self, k):
        fc = self.f[k]
        x0 = self.v[fc[0]]
        acc = (0, 0, 0)
        for i in range(1, len(fc) - 1):
            acc = add(acc, cross(sub(self.v[fc[i]], x0), sub(self.v[fc[i + 1]], x0)))
        return mul(acc, Fraction(1, 2) if isinstance(x0[0], (int, Fraction)) else 0.5)

    def volume(self, c):
        tot = 0
        for k, fc in enumerate(self.f):
            tot += dot(self.area_vec(k), sub(self.v[fc[0]], c))
        return tot / 3


def power_cells(L, sites, weights, tol=1e-12, shifts=1, sqrt=None):
    """L: 3 lattice row vectors; sites: Cartesian points; weights: list.
    Returns list of Poly (faces labelled (j, (s1,s2,s3)))."""
    n = len(sites)
    rng = range(-shifts, shifts + 1)
    images = []
    for j in range(n):
        for s in itertools.product(rng, rng, rng):
            q = sites[j]
            for d in range(3):
                q = add(q, mul(L[d], s[d]))
            images.append((j, s, q))
    h = max(abs(L[a][b]) for a in range(3) for b in range(3)) * 2
    cells = []
    for i in range(n):
        p = sites[i]
        P = Poly.cube(p, h)
        cand = []
        for j, s, q in images:
            if j == i and s == (0, 0, 0):
                continue
            dq = sub(q, p)
            cand.append((dot(dq, dq), j, s, q))
        cand.sort(key=lambda t: float(t[0]))
        wmax = max(weights) - min(weights)
        for d2, j, s, q in cand:
            rmax2 = max(float(dot(sub(x, p), sub(x, p))) for x in P.v)
            d2f = float(d2)
            # plane distance from p is (d2 + w_i - w_j)/(2 d) >= (d2 - wmax)/(2 d)
            if d2f > wmax and (d2f - wmax) ** 2 / (4 * d2f) > rmax2 * (1 + 1e-9):
                break
            a = mul(sub(q, p), 2)
            b = dot(q, q) - dot(p, p) - weights[j] + weights[i]
            P.clip(a, b, (j, s), tol)
        if any(l == 'box' for l in P.lab):
            raise RuntimeError('cell %d touches bounding box' % i)
        cells.append(P)
    return cells


def det3(L):
    return dot(L[0], cross(L[1], L[2]))
