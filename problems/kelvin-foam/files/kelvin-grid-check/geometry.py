"""Independent check of kelvin-axis-switch. Standard library, Python 3.9+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import atan2, fsum, gcd, isqrt, sqrt

E, H = (1, 1, 0), (1, 1, 1)
RATIOS = "0.0625 0.125 0.25 0.5 0.7 0.75 0.97 0.99 1".split()
T = 10**24


def dot(p, v):
    return p[0]*v[0] + p[1]*v[1] + p[2]*v[2]


def cross(p, v):
    x, y, z = p
    a, b, c = v
    return y*c-z*b, z*a-x*c, x*b-y*a


def minus(p, v):
    return tuple(x-y for x, y in zip(p, v))


def cycle(points):
    return zip(points, points[1:] + points[:1])


def cell():
    # Enumerate all lattice vectors of squared length <= 20. Also check
    # the nearest omitted shell inside [-6,6]^3 (outside implies length >= 8).
    lattice = [v for v in product(range(-6, 7, 2), repeat=3)
               if len({x % 4 for x in v}) == 1 and dot(v, v)]
    sides = {v: dot(v, v)//2 for v in lattice if dot(v, v) <= 20}
    assert len(sides) == 14 and min(dot(v, v) for v in lattice if v not in sides) == 32
    vertices = set()
    for a, b, c in combinations(sides, 3):
        det = dot(a, cross(b, c))
        if not det:
            continue
        cols = (cross(b, c), cross(c, a), cross(a, b))
        num = tuple(dot(row, (sides[a], sides[b], sides[c])) for row in zip(*cols))
        if all(dot(num, v)*det <= d*det**2 for v, d in sides.items()):
            assert all(x % det == 0 for x in num)
            vertices.add(tuple(x//det for x in num))
    assert len(vertices) == 24 and all(sorted(map(abs, p)) == [0, 1, 2] for p in vertices)
    faces = {v: {p for p in vertices if dot(v, p) == d} for v, d in sides.items()}
    edges, areas = Counter(), Counter()
    triangles, pairs = [], []
    matches = failures = 0
    for v, face in faces.items():
        other = faces[tuple(-x for x in v)]
        matches += {minus(p, v) for p in face} == other
        wrong = minus(v, (1, 0, 0))
        failures += {minus(p, wrong) for p in face} != other
        # Project away a nonzero component, then check orientation exactly.
        drop = next(t for t in range(3) if v[t])
        i, j = [k for k in range(3) if k != drop]
        ring = sorted(face, key=lambda p: atan2(2*p[j]-v[j], 2*p[i]-v[i]))
        if dot(cross(minus(ring[1], ring[0]), minus(ring[2], ring[0])), v) < 0:
            ring.reverse()
        for p, q in cycle(ring):
            assert dot(minus(p, q), minus(p, q)) == 2
            edges[p, q] += 1
        twice = tuple(map(sum, zip(*(cross(p, q) for p, q in cycle(ring)))))
        assert dot(twice, v) > 0 and cross(twice, v) == (0, 0, 0)
        areas[len(face), dot(twice, twice)//4] += 1
        if v > (0, 0, 0):
            pairs.append(twice)  # vector area of the pair, oriented along v
        for p, q in zip(ring[1:-1], ring[2:]):
            assert dot(ring[0], cross(p, q)) > 0
            triangles.append((ring[0], p, q))
    assert matches == failures == 14
    assert areas == {(4, 4): 6, (6, 27): 8}
    assert len(edges) == 72 and all(edges[q, p] == edges[p, q] == 1 for p, q in edges)
    assert len(triangles) == 44 and sum(dot(p, cross(q, t)) for p, q, t in triangles) == 6*32
    print("V/E/F/triangles, pairs matched, bad rejected:", len(vertices), len(edges)//2,
          len(faces), len(triangles), matches, failures)
    return vertices, triangles, pairs


def measure(vertices, triangles, p, r):
    # Apply the matrix once per vertex. Sum oriented determinants for volume.
    factor = (r-1)/dot(p, p)
    matrix = [tuple(((i == j) + factor*x*y)/r**(1/3) for j, y in enumerate(p))
              for i, x in enumerate(p)]
    moved = {v: tuple(dot(row, v) for row in matrix) for v in vertices}
    area, volume = [], []
    for tri in triangles:
        a, b, c = (moved[v] for v in tri)
        normal = cross(minus(b, a), minus(c, a))
        area.append(sqrt(dot(normal, normal))/2)
        volume.append(dot(a, cross(b, c))/6)
    assert min(volume) > 0
    v = fsum(volume)
    return v, fsum(area)/v**(2/3)


def bounds(pairs, p, r):
    """Integer endpoints enclosing T*H_r for the direction p/|p|."""
    d = dot(p, p)
    a, b = r.numerator, r.denominator
    den = b*b*d
    lo = 0
    for w in pairs:
        num = a*a*d*dot(w, w) + (b*b-a*a)*dot(w, p)**2
        lo += isqrt(num*T*T//den)
    return lo, lo+len(pairs)


def cube_floor(n):
    x = 1 << ((n.bit_length()+2)//3)
    while True:
        y = (2*x + n//(x*x))//3
        if y >= x:
            assert x**3 <= n < (x+1)**3
            return x
        x = y


def normalized(interval, r):
    # Bound T*S by cubing T*H and dividing by (32*r)^2 before the cube root.
    def lower(x):
        return cube_floor(x**3*r.denominator**2//(32*r.numerator)**2)
    return lower(interval[0]), lower(interval[1])+1


def rounded(lo, hi, digits):
    """Round an enclosure in units of 1/T. Both endpoints must agree."""
    base = 10**digits
    x = (2*lo*base + T)//(2*T)
    assert x == (2*hi*base + T)//(2*T)
    return f"{x//base}.{x%base:0{digits}d}"


def scan(vertices, triangles, pairs):
    grid = sorted((x, y, z) for z, y, x in combinations_with_replacement(range(33), 3)
                  if gcd(x, y, z) == 1)
    sample = grid[::100] + [E, H]
    assert len(grid) == 5239 and len(sample) == 55
    v, s = measure(vertices, triangles, E, 1)
    print("Grid, sample, rest V and S:", len(grid), len(sample), v, s)
    assert v == 32 and abs(s-(12+24*sqrt(3))/32**(2/3)) < 1e-14
    print("Rest S from integer bounds:", rounded(*normalized(bounds(pairs, E, Q(1)), Q(1)), 18))
    dv = ds = 0.
    print("r, first, second, S, gap")
    for label in RATIOS:
        r = Q(label)
        ranked = sorted((bounds(pairs, p, r), p) for p in grid)
        (first, winner), (second, next_p) = ranked[:2]
        if r == 1:
            assert first == ranked[-1][0]
        else:
            assert first[1] < second[0] and second[1] < ranked[2][0][0]
        l, u = normalized(first, r)
        m, n = normalized(second, r)
        assert u-l <= 10 and n-m <= 10
        gap = rounded(m-u, n-l, 27-len(str(m-u))) if r < 1 else "0"
        print(label, winner if r < 1 else "all", next_p if r < 1 else "-",
              rounded(l, u, 12), gap)
        for p in sample:
            v, s = measure(vertices, triangles, p, float(r))
            low, high = normalized(bounds(pairs, p, r), r)
            dv = max(dv, abs(v-32))
            ds = max(ds, abs(s-(low+high)/(2*T)))
    print("Max |dV|, |dS|:", dv, ds)
    assert dv < 2e-13 and ds < 6e-14


def constants():
    # Rational bounds on sqrt(2), sqrt(3), sqrt(6), checked by squaring.
    delta = Q(1, 10**10)
    x, y, z = (isqrt(k*10**20)*delta for k in (2, 3, 6))
    for k, root in zip((2, 3, 6), (x, y, z)):
        assert root**2 < k < (root+delta)**2
    X, Y, Z = x+delta, y+delta, z+delta
    assert (Q(8, 3)-16*(1-Q(97, 100)**3))*y-2 > Q("0.19872")
    # Lower bounds on the three cone ratios, with sqrt(6) rationalized.
    ratios = 28*x-32, 64*z/3-32*X, 48-16*Z
    assert min(ratios) > Q("7.000947")
    assert (4+12*Y)/8+5*X/64 < Q("3.209")
    assert (4+4*y)*Q(63, 64)/Q(3, 4) > Q("14.343")
    assert 16*X/(1+y/2) < Q("12.126")
    print("Analytic bounds passed")


def crossing(pairs):
    def difference(r):
        l, u = bounds(pairs, E, r)
        m, n = bounds(pairs, H, r)
        assert u < m or l > n
        return l-n, u-m
    left, right = Q(1, 2), Q(3, 4)
    assert difference(left)[1] < 0 < difference(right)[0]
    for _ in range(28):
        mid = (left+right)/2
        if difference(mid)[1] < 0:
            left = mid
        else:
            right = mid
    assert right-left == Q(1, 2**30) < Q(1, 10**9)
    for r in (left, right):
        print(r, float(r), "10^24 D in", difference(r))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    vertices, triangles, pairs = cell()
    constants()
    scan(vertices, triangles, pairs)
    crossing(pairs)
