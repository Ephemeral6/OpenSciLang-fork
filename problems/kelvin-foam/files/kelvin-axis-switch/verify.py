"""Reproduce the cell checks, angular search and two-direction sign bracket.
Python 3.9+ with the standard library. Run without -O to retain assertions.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import fsum, gcd, isqrt, sqrt


def dot(p, q):
    return sum(x*y for x, y in zip(p, q))


def sub(p, q):
    return tuple(x-y for x, y in zip(p, q))


def norm(p):
    return sqrt(dot(p, p))


def unit(p):
    return tuple(x/norm(p) for x in p)


def cross(p, q):
    a, b, c = p
    d, e, f = q
    return (b*f-c*e, c*d-a*f, a*e-b*d)


def build():
    signs = (-1, 1)
    vertices = {p for i, j in product(signs, repeat=2)
                for p in permutations((0, i, 2*j))}
    assert len(vertices) == 24
    shifts = sorted({p for i in signs for p in permutations((4*i, 0, 0))}
                    | set(product((-2, 2), repeat=3)))
    faces = {s: {p for p in vertices if 2*dot(p, s) == dot(s, s)}
             for s in shifts}
    assert Counter(map(len, faces.values())) == {4: 6, 6: 8}
    edges, triangles = Counter(), []
    for s, face in faces.items():
        opposite = faces[sub((0, 0, 0), s)]
        assert {sub(p, s) for p in face} == opposite
        # Negative control: the wrong translation must not match.
        bad = sub(s, (1, 0, 0))
        assert {sub(p, bad) for p in face} != opposite
        ring = [min(face)]
        while len(ring) < len(face):
            ring.append(min(p for p in face.difference(ring)
                            if dot(sub(p, ring[-1]), sub(p, ring[-1])) == 2))
        for p, q in zip(ring, ring[1:] + ring[:1]):
            assert dot(sub(p, q), sub(p, q)) == 2
            edges[tuple(sorted((p, q)))] += 1
        triangles.extend((ring[0], p, q) for p, q in zip(ring[1:], ring[2:]))
    assert len(edges) == 36 and set(edges.values()) == {2}
    return triangles


def measure(triangles, u, r):
    def deform(p):
        k = (r-1)*dot(p, u)
        return tuple(r**(-1/3)*(x+k*y) for x, y in zip(p, u))
    areas, volumes = [], []
    for tri in triangles:
        p, q, t = map(deform, tri)
        normal = cross(sub(q, p), sub(t, p))
        areas.append(norm(normal)/2)
        volumes.append(abs(dot(p, normal))/6)
    v = fsum(volumes)
    return v, fsum(areas)/v**(2/3)


def score(u, r):
    x, y, z = u

    def g(t):
        return sqrt(r*r+(1-r*r)*t*t)
    h = 4*sum(map(g, u)) + 6*sqrt(3)*sum(
        g(t/sqrt(3)) for t in (x+y+z, x+y-z, x-y+z, x-y-z))
    return h/(32*r)**(2/3)


def bracket():
    # D = H(110) - H(111). Outward rational bounds on every radical.
    scale = 10**24

    def sign(r):
        lo = hi = 4*r
        for coeff, q in [(8, (1+r*r)/2), (12, 2+r*r), (12*r-6, Q(3)),
                         (-12, (1+2*r*r)/3), (-6, 3*(1+8*r*r))]:
            m = isqrt(q.numerator*scale**2//q.denominator)
            bounds = [coeff*Q(j, scale) for j in (m, m+1)]
            lo += min(bounds)
            hi += max(bounds)
        assert lo > 0 or hi < 0
        return 1 if lo > 0 else -1

    left, right = Q(1, 2), Q(3, 4)
    assert sign(left) == -1 and sign(right) == 1
    while right-left > Q(1, 10**9):
        mid = (left+right)/2
        if sign(mid) < 0:
            left = mid
        else:
            right = mid
    print("D changes from - to + between", left, "and", right)
    print("approximately", float(left), float(right))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    triangles = build()
    grid = [(x, y, z) for x in range(1, 33) for y in range(x+1)
            for z in range(y+1) if gcd(x, y, z) == 1]
    print("directions", len(grid), "triangles", len(triangles))
    v, s = measure(triangles, (1, 0, 0), 1)
    assert v == 32 and abs(s-(12+24*sqrt(3))/32**(2/3)) < 1e-12
    print("V, S at rest", v, s)
    dv = ds = 0.0
    for r in (1/16, 1/8, 1/4, 1/2, 0.70, 0.75, 0.97, 0.99, 1):
        for p in grid[::100] + [(1, 1, 0), (1, 1, 1)]:
            u = unit(p)
            v, s = measure(triangles, u, r)
            dv = max(dv, abs(v-32))
            ds = max(ds, abs(s-score(u, r)))
        scores = sorted((score(unit(p), r), p) for p in grid)
        best, direction = scores[0]
        print(r, direction if r < 1 else "tie", "%.12f" % best,
              "gap %.3g" % (scores[1][0]-best))
        if r <= 1/8:
            assert direction == (1, 1, 0)
        if 0.97 <= r < 1:
            assert direction == (1, 1, 1)
        if r == 1:
            assert scores[-1][0] == best
    print("max abs errors in V, S", dv, ds)
    assert max(dv, ds) < 1e-10
    bracket()


if __name__ == "__main__":
    main()
