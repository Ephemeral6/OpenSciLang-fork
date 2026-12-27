#!/usr/bin/env python3
"""Finite checks accompanying kelvin-bv-lattice, Python 3.9+, standard library.

Run python3 -B check.py (do not use -O). The only input file is claim.json.
No mesh, simulation, remote access or theorem prover. Geometry input is the
symbolic incidence recipe in Mingyu Jeong, v2, section 5.1, pp. 30-33:
https://hexagonmath.org/pdf/2612.02396v2#page=30 (CC BY 4.0).
Numerical inputs and their derivation are listed in tube.md, section 8.
- dainuofei, [《给定几何界，曲面韦尔–费伦泡沫在任意有限超胞中没有二阶省膜方向》](../../entries/kelvin-bloch-band.md),
  [geometry, sections 4 and 8](../kelvin-bloch-band/proof.md).
- dainuofei, [《给定几何和谱界，即使周期盒也能变形，曲面韦尔–费伦泡沫在任意周期的小形变下仍不能省膜》](../../entries/kelvin-moving-lattice.md),
  [bounds, sections 3 and 4](../kelvin-moving-lattice/bounds.md).
Original implementation and output: dainuofei with OpenAI Codex (GPT-6),
CC BY 4.0, https://creativecommons.org/licenses/by/4.0/
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, permutations, product
import json
from math import isqrt
from pathlib import Path


# Points have coordinates j/4 or j/4 + s with s in {+/-a, +/-b, +/-u}.
# Code a, b, u by the *formal* offsets 1, 2, 3. Expressions below never add
# two offsets. Only equality and congruence under shifts by periods are used.
B = 16
PER = 8 * B
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
ZERO = (0, 0, 0)


def add(x, y):
    return (x[0]+y[0], x[1]+y[1], x[2]+y[2])


def sub(x, y):
    return (x[0]-y[0], x[1]-y[1], x[2]-y[2])


def mul(n, x):
    return (n*x[0], n*x[1], n*x[2])


def det(x, y, z):
    return sum(x[i] * (y[(i+1) % 3]*z[(i+2) % 3] -
                       y[(i+2) % 3]*z[(i+1) % 3]) for i in range(3))


def sites():
    return tuple(tuple(B*int(x) for x in s)
                 for s in ("000", "444", "204", "604", "420", "460", "042", "046"))


def station_orbit(points):
    """Canonical common-translation representative in quarter units."""
    def residue(x):
        return tuple(t % 8 for t in x)

    z = min(points, key=residue)
    shift = sub(z, residue(z))
    return tuple(sorted(sub(v, shift) for v in points))


def site_links():
    # Site data only. This path uses no polygon cycles or geometric parameters.
    z = [tuple(i//B for i in v) for v in sites()]
    # A basic-cell translation preserving the site set must send 000 to a site.
    assert [t for t in z if {tuple(x % 8 for x in add(v, t)) for v in z} == set(z)] == [ZERO]
    copies = [add(v, mul(8, t)) for t in product((-1, 0, 1), repeat=3) for v in z]

    def near(v, w):
        return 0 < sum(i*i for i in sub(v, w)) <= 24

    groups = {r: set() for r in range(2, 6)}
    for p in z:
        nb = [q for q in copies if near(p, q)]
        assert len(nb) == (12 if p in z[:2] else 14)
        for r in groups:
            for rest in combinations(nb, r-1):
                if all(near(x, y) for x, y in combinations(rest, 2)):
                    groups[r].add(station_orbit((p,) + rest))
    assert tuple(len(groups[r]) for r in range(2, 6)) == (54, 92, 46, 0)
    # A 5-step closed walk on either of these cycles must wind once.
    for p, q, cycle in [
        (z[0], z[2], (z[6], z[4], (4, -2, 0), (0, -4, 2), (-2, 0, 4))),
        (z[2], z[6], ((-2, 0, 4), z[0], z[4], z[1], z[7])),
    ]:
        assert set(cycle) == {x for x in copies if near(x, p) and near(x, q)}
        for i, j in combinations(range(5), 2):
            assert near(cycle[i], cycle[j]) == (j-i in (1, 4))
    return groups


def symbol_test():
    # Only check that the supplied intervals would distinguish the symbols.
    intervals = [(0, 0)]
    for lo, hi in [(63989, 63990), (29294, 29295), (40804, 40805)]:
        for x, y in [(lo, hi), (-hi, -lo)]:
            assert 4*x//100000 == 4*y//100000
            intervals.append((4*x % 100000, 4*y % 100000))
    seq = sorted(intervals)
    assert all(s[1] < t[0] for s, t in zip(seq, seq[1:]))
    assert B > 6


def templates():
    # Jeong's A=(0,b,a), U=(u,u,u), B'=(a,0,b), D=(0,1/2,1).
    A, U, Bp, D = (0, 2, 1), (3, 3, 3), (1, 0, 2), (0, 2*B, 4*B)

    def mirror(v):
        return (v[0], -v[1], v[2])

    def other(v):
        return tuple(4*B - x for x in v[::-1])

    def top(v):
        return (v[0], v[1], 8*B-v[2])

    z = sites()
    return [
        ((z[0], z[2]), (A, U, Bp, mirror(U), mirror(A))),
        ((z[2], z[6]), (D, A, U, other(U), other(A))),
        ((sub(z[3], (PER, 0, 0)), z[2]),
         (mirror(A), A, D, top(A), top(mirror(A)), mirror(D))),
    ]


def canonical_cycle(cyc):
    return min(w[i:] + w[:i] for w in (cyc, cyc[::-1]) for i in range(len(w)))


def faces():
    """One representative per 2Z^3 orbit, including the actual lifted sites."""
    symbol_test()
    by_mid = {}
    stamps = Counter()
    for perm in permutations(range(3)):
        parity = sum(perm[i] > perm[j] for i, j in combinations(range(3), 2)) % 2
        for signs in product([-1, 1], repeat=3):
            def action(v):
                return tuple(signs[i]*v[perm[i]]+4*B*parity for i in range(3))

            assert {tuple(c % PER for c in action(z)) for z in sites()} == set(sites())
            for kind, (pair, cyc) in enumerate(templates(), 1):
                p, q = map(action, pair)
                mid = tuple(c//2 for c in add(p, q))
                shift = tuple(c//PER*PER for c in mid)
                key = sub(mid, shift)
                item = (kind, tuple(sorted((sub(p, shift), sub(q, shift)))),
                        canonical_cycle(tuple(sub(action(x), shift) for x in cyc)))
                assert by_mid.setdefault(key, item) == item
                stamps[key] += 1
    assert Counter(t[0] for t in by_mid.values()) == {1: 24, 2: 24, 3: 6}
    assert all(stamps[k] == (8 if t[0] == 3 else 2) for k, t in by_mid.items())
    return [by_mid[k] for k in sorted(by_mid)]


def connected_lifts(base):
    """Recover the three integer period translations by loops at one site."""
    def unpack(z):
        offset = tuple(x//PER for x in z)
        return sites().index(sub(z, mul(PER, offset))), offset

    adj = defaultdict(list)
    for _, (p, q), _ in base:
        i, a = unpack(p)
        j, b = unpack(q)
        adj[i].append((j, sub(b, a)))
        adj[j].append((i, sub(a, b)))
    offsets = {0: ZERO}
    tree = []
    queue = deque([0])
    loops = set()
    while queue:
        i = queue.popleft()
        for j, step in adj[i]:
            new = add(offsets[i], step)
            if j not in offsets:
                offsets[j] = new
                tree.append((i, j))
                queue.append(j)
            else:
                loops.add(sub(new, offsets[j]))
    assert len(offsets) == 8 and len(tree) == 7
    # The last column is C(x_1 e_1) divided by one chamber volume.
    mat = [[int(x == i)-int(x == j) for i, j in tree] + [1] for x in range(8)]
    signed = 0
    for perm in permutations(range(8)):
        if any(mat[x][c] == 0 for x, c in enumerate(perm)):
            continue
        term = (-1)**sum(perm[i] > perm[j] for i, j in combinations(range(8), 2))
        for x, c in enumerate(perm):
            term *= mat[x][c]
        signed += term
    assert abs(signed) == 8
    print("VOLUME abs(det) seven edges and unit column", abs(signed))
    basis = next(t for t in combinations(sorted(loops), 3) if abs(det(*t)) == 1)
    print("LIFT cycles", basis, "det", det(*basis))


# A row Hermite basis is (a,b,c), (0,d,e), (0,0,f).
def lattices(n):
    for a in range(1, n+1):
        if n % a:
            continue
        for d in range(1, n//a+1):
            if n % (a*d):
                continue
            f = n//(a*d)
            for b, c, e in product(range(d), range(f), range(f)):
                yield (a, b, c, d, e, f)


def diag(x, y, z):
    return (x, 0, 0, y, 0, z)


class Quotient:
    def __init__(self, hnf):
        self.h = hnf
        a, b, c, d, e, f = hnf
        self.basis = ((a, b, c), (0, d, e), (0, 0, f))
        self.cells = list(product(range(a), range(d), range(f)))
        self.n = len(self.cells)
        assert self.n == det(*self.basis)

    def mod(self, v, step=1):
        x, y, z = v
        a, b, c, d, e, f = self.h
        p, x = divmod(x, a*step)
        q, y = divmod(y-p*b*step, d*step)
        return (x, y, (z-(p*c+q*e)*step) % (f*step))

    def contains(self, v):
        # Determinant test is independent of the divmod representation.
        a, b, c = self.basis
        return all(x % self.n == 0 for x in (det(v, b, c), det(a, v, c), det(a, b, v)))

    def spectrum_matrix(self):
        ix = {v: i for i, v in enumerate(self.cells)}
        L = [[0] * self.n for _ in self.cells]
        for i, v in enumerate(self.cells):
            for direction in AXES:
                j = ix[self.mod(add(v, direction))]
                L[i][i] += 1
                L[j][j] += 1
                L[i][j] -= 1
                L[j][i] -= 1
        return L


def histogram(records):
    return tuple(sorted(Counter(Counter(records).values()).items()))


def contacts(base, group, drop_shifts=False):
    """Audit incidences by vertex and edge, not only global f/e/v totals."""
    def point(v):
        return group.mod(add(v, offset), PER)

    edge_faces, vertex_faces = defaultdict(list), defaultdict(list)
    degree = Counter()
    face_labels = []
    for cell in group.cells:
        offset = mul(PER, cell)
        for _, lifts, polygon in base:
            if drop_shifts:
                lifts = [tuple(x % PER for x in z) for z in lifts]
            pair = frozenset(map(point, lifts))
            cycle = tuple(map(point, polygon))
            assert len(pair) == 2 and len(set(cycle)) == len(cycle)
            degree.update(pair)
            face_labels.append(pair)
            for x, y in zip(cycle, cycle[1:] + cycle[:1]):
                edge_faces[tuple(sorted((x, y)))].append(pair)
                vertex_faces[x].append(pair)
    n = group.n
    assert len(face_labels) == 54*n
    assert len(edge_faces) == 92*n and len(vertex_faces) == 46*n
    assert len(degree) == 8*n and Counter(degree.values()) == {12: 2*n, 14: 6*n}

    def check_links(pairs, count):
        labels = frozenset().union(*pairs)
        assert len(labels) == count, "wrong number of labels at a junction"
        assert len(pairs) == len(set(pairs)) == count*(count-1)//2
        return labels

    triples = {edge: check_links(pairs, 3) for edge, pairs in edge_faces.items()}
    stars = {v: check_links(pairs, 4) for v, pairs in vertex_faces.items()}
    arms = defaultdict(list)
    equal_extra = 0
    for (x, y), tri in triples.items():
        assert tri <= stars[x] and tri <= stars[y]
        arms[x].append(tri)
        arms[y].append(tri)
        equal_extra += int(stars[x]-tri == stars[y]-tri)
    for v, qs in stars.items():
        assert len(arms[v]) == 4
        assert set(arms[v]) == {qs - {i} for i in qs}

    graph = defaultdict(set)
    for i, j in face_labels:
        graph[i].add(j)
        graph[j].add(i)
    stack, reached = [next(iter(graph))], set()
    while stack:
        v = stack.pop()
        if v not in reached:
            reached.add(v)
            stack.extend(graph[v] - reached)
    # Incidence rank is |vertices|-1 by the tree argument in transfer.md.
    assert len(reached) == 8*n
    return (histogram(face_labels), histogram(triples.values()),
            histogram(stars.values()), equal_extra)


def lifted_patterns(base):
    """Extract the exact translation tests for repeated indexed contacts."""
    def residue(x):
        return tuple(t % PER for t in x)

    def repeats(strata):
        classes = defaultdict(list)
        for labels in strata:
            site = {residue(t): t for t in labels}
            assert len(site) == len(labels)
            root = min(site)
            classes[tuple(sorted(site))].append({i: sub(site[i], site[root]) for i in site})
        assert max(map(len, classes.values())) == 2
        conditions = Counter()
        for cls in classes.values():
            if len(cls) == 2:
                v, w = cls
                # Each relative lift difference must be a period.
                tests = {test_shift(sub(v[i], w[i])) for i in v if v[i] != w[i]}
                assert len(tests) == 1, tests
                conditions[tests.pop()] += 1
        return conditions

    def test_shift(delta):
        assert all(x % PER == 0 for x in delta)
        d = tuple(x//PER for x in delta)
        return max(d, mul(-1, d))

    edges = defaultdict(set)
    stars = defaultdict(set)
    pairs = []
    for _, pair, cycle in base:
        pairs.append(pair)
        for x, y in zip(cycle, cycle[1:] + cycle[:1]):
            stars[residue(x)].update(sub(z, sub(x, residue(x))) for z in pair)
            assert residue(x) != residue(y)
            x, y = sorted((x, y), key=residue)
            shift = sub(x, residue(x))
            edges[(sub(x, shift), sub(y, shift))].update(sub(z, shift) for z in pair)
    assert len(stars) == 46 and all(len(s) == 4 for s in stars.values())
    assert len(edges) == 92 and all(len(s) == 3 for s in edges.values())
    extra = Counter()
    for endpoints, tri in edges.items():
        end_sites = []
        for x in endpoints:
            star = {add(z, sub(x, residue(x))) for z in stars[residue(x)]}
            assert tri < star
            end_sites.append((star-tri).pop())
        x, y = end_sites
        if residue(x) == residue(y):
            extra[test_shift(sub(x, y))] += 1
    # Compare *which* lifted groups, not only the three totals.
    predicted = site_links()
    for r, strata in enumerate((pairs, edges.values(), stars.values()), 2):
        actual = set()
        for labels in strata:
            assert all(t % B == 0 for v in labels for t in v)
            pts = [tuple(t//B for t in v) for v in labels]
            actual.add(station_orbit(pts))
        assert len(actual) == len(strata)
        assert actual == predicted[r]
    print("SITE cliques vs cycles", tuple(len(predicted[r]) for r in range(2, 6)),
          "F1/F2 links are 5-cycles")
    return [repeats(pairs), repeats(edges.values()), repeats(stars.values()), extra]


def contact_prediction(group):
    n = group.n
    s = sum(group.contains(d) for d in AXES)
    counts = []
    for strata, doubles in ((54, 9), (92, 14), (46, 5)):
        hist = {1: n*(strata-2*doubles*s), 2: n*doubles*s}
        counts.append(tuple((k, v) for k, v in hist.items() if v))
    return tuple(counts) + (4*n*s,)


def solve_green(group):
    """Solve (L + 11^t/N) u = e0 - 1/N by fraction-free elimination."""
    n = group.n
    L = group.spectrum_matrix()
    cols = range(n)
    assert all(sum(row) == 0 for row in L)
    M = [[n*x+1 for x in row] + [n*int(i == 0)-1] for i, row in enumerate(L)]
    old = 1
    for i in cols:
        pivot = M[i][i]
        assert pivot > 0
        for k in range(i+1, n):
            for j in range(i+1, n+1):
                value = M[k][j]*pivot - M[k][i]*M[i][j]
                M[k][j], remainder = divmod(value, old)
                assert remainder == 0
        old = pivot
    u = [Q(0)]*n
    for i in reversed(cols):
        u[i] = (Q(M[i][-1]) - sum(M[i][j]*u[j] for j in range(i+1, n))) / M[i][i]
    assert sum(u) == 0
    assert all(sum(L[i][j]*u[j] for j in cols) == int(i == 0)-Q(1, n) for i in cols)
    energy = sum(L[i][j]*u[i]*u[j] for i in cols for j in cols if L[i][j])
    assert energy == u[0] == max(u)
    s = sum(group.contains(d) for d in AXES)
    bound = Q(n*n-1, 12*n)
    assert u[0] <= bound
    assert (u[0] == bound) == (n == 1 or s == 2)
    if n > 1:
        assert u[0] >= Q((n-1)**2, 2*(3-s)*n*n)
    return u[0]


def walk_kernel(bound):
    """Signed walks on Z^3, without reducing any vertices modulo a lattice."""
    seq = [{ZERO: 1}]
    for _ in range(bound):
        row = Counter()
        for v, coeff in seq[-1].items():
            row[v] += 6*coeff
            for d in AXES:
                row[sub(v, d)] -= coeff
                row[add(v, d)] -= coeff
        seq.append(row)
    return seq


def green_by_walks(group, kernels):
    n = group.n
    if n == 1:
        return Q(0)
    # p[j] is tr(L**j). Newton identities give the elementary sums.
    p = [0]
    elem = [1]
    for j in range(1, n):
        p.append(n*sum(c for v, c in kernels[j].items() if group.contains(v)))
        s = sum((-1)**(l-1)*p[l]*elem[j-l] for l in range(1, j+1))
        q, rem = divmod(s, j)
        assert rem == 0 and q > 0
        elem.append(q)
    return Q(elem[n-2], n*elem[n-1])


def extra_green():
    # Include lengths 1 and 2 (loops and parallel edges).
    for m in (1, 2, 3, 4, 5, 8, 17, 32, 64):
        got = solve_green(Quotient(diag(m, 1, 1)))
        assert got == Q(m*m-1, 12*m)
        print("TUBE", m, "g", got)
    for shape in [(2, 2, 2), (3, 3, 3), (4, 4, 4), (6, 6, 1), (2, 3, 4)]:
        # Small cosine tables for an independent check on rectangular quotients.
        eigen = {1: [0], 2: [0, 4], 3: [0, 3, 3], 4: [0, 2, 4, 2],
                 6: [0, 1, 3, 4, 3, 1]}
        group = Quotient(diag(*shape))
        val = solve_green(group)
        spec = product(*(eigen[l] for l in shape))
        assert val == sum(Q(1, sum(p)) for p in spec if sum(p)) / group.n
        print("BOX", shape, "g", val)
    # If one identified parallel edges in the two-cycle, g would be doubled.
    assert solve_green(Quotient(diag(2, 1, 1))) == Q(1, 8) != Q(1, 4)


def direction_bounds():
    """Rational bounds in tube.md, section 8. No true mesh computation."""
    scale = 10**12

    def root(q):
        z = isqrt(q.numerator*scale**2//q.denominator)
        assert z*z <= q*scale**2 < (z+1)**2
        return Q(z, scale), Q(z+1, scale)

    def outward(a, b, digits=7):
        d = 10**digits
        lo, hi = a*d//1, -((-b*d)//1)
        assert 0 <= Q(lo, d) <= a <= b <= Q(hi, d)
        def fmt(x):
            return str(x//d) + "." + str(x % d).zfill(digits)
        return "[" + fmt(lo) + ", " + fmt(hi) + "]"

    # Inputs: Jeong v2 p.10 and kelvin-bloch-band proof.md section 4.
    areas = [(Q(".438011"), Q(".438015")),
             (Q(".305227"), Q(".305231")),
             (Q(".552589"), Q(".552594"))]
    centers = [(Q(".43801317402927"), Q(".43801317403525")),
               (Q(".30522875295197"), Q(".30522875296525")),
               (4*Q(".1381479051899790"), 4*Q(".1381479051899791"))]
    j = Q(".000002062")
    for (a, b), (u, v) in zip(areas, centers):
        assert a < u*(1-j) <= v*(1+j) < b
    p, q, r = (b for _, b in areas)
    defect = 24*(root(Q(5, 4))[1]*p + root(Q(3, 2))[1]*q) + 6*r-24
    assert root(Q(5, 4))[0] > Q("1.118")
    assert defect < Q(".040663")
    eps = Q(".040663")/(12*Q("1.118"))
    assert eps < Q(".003031")

    # For every chamber, integer upper weights approximate A_i/sqrt(norm2/4).
    # Max over unit transverse directions = max projected norm over all signs.
    weights = {}
    for length2, area in ((20, p), (24, q), (16, r)):
        lo = root(Q(length2, 4))[0]
        weights[length2] = -((-scale*area/lo)//1)
        assert Q(weights[length2], scale)**2 * Q(length2, 4) >= area**2
    src = [tuple(a//B for a in x) for x in sites()]
    cloud = [add(x, mul(8, t)) for t in product((-1, 0, 1), repeat=3) for x in src]
    model = []
    for i, x in enumerate(src):
        states = {(0, 0)}
        hit = Counter()
        for y in cloud:
            diff = sub(y, x)
            norm = sum(t*t for t in diff)
            if 0 < norm <= 24:
                hit[norm] += 1
                assert all(t % 2 == 0 for t in diff)
                dy, dz = (weights[norm]*(t//2) for t in diff[1:])
                states = {(s+a*dy, t+a*dz) for s, t in states for a in (-1, 1)}
        assert hit == ({20: 12} if i < 2 else {20: 4, 24: 8, 16: 2})
        w = max(s*s+t*t for s, t in states)
        model.append(root(Q(w, 4*scale**2))[1])
    assert max(model[:2]) < Q("1.412557")
    assert max(model[2:]) < Q("1.442808")
    # Contrast with direct support in (0,3,2)/sqrt(13) for site 000,
    # and along a transverse F3 axis for the corresponding 14-faced cell.
    support12 = 2*p*root(Q(13, 5))[0]
    support14 = 2*p/root(Q(5))[1]+4*q/root(Q(6))[1]+r
    assert 0 <= max(model[:2])-support12 < Q(1, 10**10)
    assert 0 <= max(model[2:])-support14 < Q(1, 10**10)
    # The endpoints enclose the maxima in the *site model with upper areas*.
    # Use explicit directions for the lower sides and all signs for the upper.
    # Check also the 204 chamber (long axis parallel to the tube).
    support204 = 2*root(Q(2))[0]*(p/root(Q(5))[1]+2*q/root(Q(6))[1])
    assert all(0 <= v-support204 < Q(1, 10**10) for v in model[2:4])
    assert all(0 <= v-support12 < Q(1, 10**10) for v in model[:2])
    assert all(0 <= v-support14 < Q(1, 10**10) for v in model[4:])
    print("DIRECTION site model Z12 and Z14 maxima (upper areas)",
          outward(support12, max(model[:2])), outward(support14, max(model[2:])))

    lower = 2*root(Q(13, 5))[0]*(areas[0][0]-eps/2) - 2*root(p*eps/65)[1]
    up12 = Q("1.412557")+root(12*p*eps)[1]
    up14 = Q("1.442808")+root((4*p+8*q)*eps)[1]
    upper = max(up12, up14)
    assert Q("1.3986") < lower < upper < Q("1.5556")
    print("DIRECTION M_perp", outward(lower, upper))
    # Inputs: kelvin-moving-lattice bounds.md sections 3-4.
    zl, zh = Q("7.05111"), Q("7.05113")
    assert zl < Q("21.15335051")/3 <= Q("21.15336143")/3 < zh
    left, right = 2*zl*Q(".331853")/Q("1.5556")**2, 2*zh*Q(".586838")/Q("1.3986")**2
    assert Q("1.9339") < left < right < Q("4.2308")
    print("DIRECTION zero strain limit using rounded inputs", outward(left, right))


def scalar_tube():
    # Reduced 1D problem from tube.md, unit translation cost in one direction.
    # At prescribed min/max vertices, solve by the two linear interpolants.
    # Independently apply the difference of the two cycle Green functions.
    tested = 0
    for m in range(2, 65):
        vals = []
        for d in range(1, m):
            den = d*(m-d)
            z = [-den+2*j*(m-d) if j <= d else den-2*(j-d)*d for j in range(m)]
            assert min(z) == z[0] == -den and max(z) == z[d] == den
            energy = 0
            for j in range(m):
                q = (j-d) % m
                assert z[j] == j*(m-j) - q*(m-q)
                assert (2*z[j]-z[j-1]-z[(j+1) % m]
                        == 2*m*(int(j == d)-int(j == 0)))
                energy += (z[j]-z[j-1])**2
            assert Q(energy, den**2) == Q(4*m, den)
            # Half the second derivative, spacing 2 in the axial direction.
            vals.append(Q(m*energy, 8*den**2))
            tested += 1
        best = min(vals)
        assert best == Q(m*m, 2*((m*m)//4))
        assert {j for j, v in enumerate(vals, 1) if v == best} == {m//2, m-m//2}
        if m in (2, 3, 4, 5, 9, 63, 64):
            print("PROFILE", m, "min mE/8", best)
    print("PROFILE exact length/offset checks", tested)


def transport(base, group, tube=False):
    """Shortest paths, their cut witnesses, and one path family per orbit.

    Each BFS root is in the fundamental eight sites. Translating those eight
    trees gives one route for every ordered chamber pair. Parallel faces have
    different orbit indices even when they join the same two chamber labels.
    """
    def shift(x, j):
        return group.mod(add(x, mul(PER, j)), PER)

    def bfs(adj, start):
        dist, parent = {start: 0}, {}
        q = deque([start])
        order = []
        while q:
            i = q.popleft()
            order.append(i)
            for j, face in adj[i]:
                if j not in dist:
                    dist[j] = dist[i]+1
                    parent[j] = (i, face)
                    q.append(j)
        assert len(order) == len(adj)
        assert all(abs(dist[i]-dist[j]) <= 1 for i in adj for j, _ in adj[i])
        return dist, parent, order

    lattice = {j: [(group.mod(add(j, mul(sign, a))), None)
                   for sign in (-1, 1) for a in AXES] for j in group.cells}
    grid = bfs(lattice, ZERO)[0]
    ell = max(grid.values())
    adj = defaultdict(list)
    multiplicity = Counter()
    for j in group.cells:
        for number, (_, (a, b), _) in enumerate(base):
            i, k = shift(a, j), shift(b, j)
            adj[i].append((k, number))
            adj[k].append((i, number))
            multiplicity[number] += 1
    assert len(adj) == 8*group.n and max(map(len, adj.values())) == 14
    assert multiplicity == Counter({i: group.n for i in range(54)})
    for i, entries in adj.items():
        for k, _ in entries:
            offset = tuple(y//PER-x//PER for x, y in zip(i, k))
            assert grid[group.mod(offset)] <= 3

    length_sum = diam = 0
    loads = [0]*54
    for root in sites():
        assert root in adj and all(shift(root, j) in adj for j in group.cells)
        dist, parent, order = bfs(adj, root)
        diam = max(diam, max(dist.values()))
        length_sum += sum(dist.values())
        size = Counter(order)
        for i in reversed(order[1:]):
            p, face = parent[i]
            loads[face] += size[i]
            size[p] += size[i]
        assert size[root] == len(adj)
        if root == ZERO:
            assert all(dist[p] <= 2 for p in sites())
            assert all(dist[shift(ZERO, j)] <= 2*grid[j] for j in group.cells)
            if tube:
                # A unit imbalance between two copies of the 000 site.
                # The x-coordinate on the length-2m circle is 1-Lipschitz
                # on every face adjacency. The shortest path attains its cost.
                n = group.n
                end = shift(ZERO, (n//2, 0, 0))
                phi = {i: min(i[0], n*PER-i[0]) for i in adj}
                assert all(2*abs(phi[i]-phi[k]) <= PER for i in adj for k, _ in adj[i])
                assert dist[end] == 2*(n//2)
                assert 2*(phi[end]-phi[ZERO]) == PER*dist[end]
                balance = Counter()
                v = end
                for _ in range(dist[end]):
                    p, _ = parent[v]
                    balance[v] += 1
                    balance[p] -= 1
                    v = p
                assert v == ZERO
                assert all(balance[k] == int(k == end)-int(k == ZERO) for k in adj)
                if n in (1, 2, 3, 8, 63, 64):
                    print("TRANSPORT tube", n, "unit cost", dist[end])
    assert sum(loads) == length_sum and max(loads) <= 8*len(adj)*diam
    assert ell <= 3*diam and diam <= 2*ell+4
    return diam, max(loads), length_sum*group.n


def verify_claim(counts):
    doc = json.loads(Path(__file__).with_name("claim.json").read_text(encoding="utf-8"))
    tests = Counter()
    for row in doc["cases"]:
        a, b, c, d, e, f, k = (row["inputs"][s] for s in "abcdefk")
        h = (a, b, c, d, e, f)
        ok = min(a, d, f) >= 1 and 0 <= b < d and 0 <= c < f and 0 <= e < f and k >= 0
        if ok:
            assert row["kind"] != "invalid"
            # Expected answers come from actual contact dictionaries, not the formula.
            assert (counts[h] >= k) == row["expected"], row["name"]
        else:
            assert row["kind"] == "invalid"
        tests[row["kind"]] += 1
    print("CLAIM direct pair counts", sorted(tests.items()))


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    base = faces()
    connected_lifts(base)
    tests = lifted_patterns(base)
    for tag, data, unit in zip(("pair", "triple", "star", "same-extra"), tests, (9, 14, 5, 4)):
        assert data == {d: unit for d in AXES}
        print("SHIFT", tag, tuple(data[d] for d in AXES))
    kernels = walk_kernel(7)
    counts = {}
    lost = totals = 0
    transport_stats = []
    sample = {diag(1, 1, 1), diag(2, 1, 1), diag(2, 2, 1), diag(2, 2, 2),
              (1, 0, 1, 1, 1, 2), (1, 1, 0, 2, 0, 1)}
    for n in range(1, 9):
        rows = []
        for h in lattices(n):
            group = Quotient(h)
            assert group.n == n and h not in counts
            hist = contacts(base, group)
            assert hist == contact_prediction(group)
            transport_stats.append(transport(base, group))
            counts[h] = sum(count for _, count in hist[0])
            assert sum(mult*count for mult, count in hist[0]) == 54*n
            g = solve_green(group)
            assert g == green_by_walks(group, kernels)
            rows.append(g)
            if h in sample:
                print("SAMPLE", h, "mult:count", hist, "g", g, "pressure rank", 8*n-1)
            totals += n
            if n > 1:
                try:
                    contacts(base, group, drop_shifts=True)
                except AssertionError as err:
                    assert str(err) == "wrong number of labels at a junction"
                    lost += 1
                else:
                    raise AssertionError(("dropped shifts were not detected", h))
        print("INDEX", n, "sublattices", len(rows), "min/max g", min(rows), max(rows))
    print("TOTAL sublattices", len(counts), "cells", totals,
          "faces/edges/vertices", (54*totals, 92*totals, 46*totals))
    print("DROP SHIFTS rejected", lost, "of", len(counts)-1)
    print("TRANSPORT quotients", len(transport_stats),
          "diameter max", max(row[0] for row in transport_stats),
          "max routed face load", max(row[1] for row in transport_stats),
          "total pair distances", sum(row[2] for row in transport_stats))
    for m in range(1, 65):
        transport(base, Quotient(diag(m, 1, 1)), tube=True)
    extra_green()
    scalar_tube()
    direction_bounds()
    verify_claim(counts)
    print("FINITE CHECKS PASSED")


if __name__ == "__main__":
    main()
