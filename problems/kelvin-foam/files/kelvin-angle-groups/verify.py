"""Finite certificate for kelvin-angle-groups. Python >= 3.9, standard library.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. No input files or network.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O")

GRID = 10**36


def root_floor(k, r):
    assert k >= 0 and r in (2, 3)
    if r == 2:
        a = isqrt(k)
    else:
        a, b = 0, 1 << ((k.bit_length() + 2) // 3)
        while b - a > 1:
            mid = (a + b) // 2
            if mid**3 <= k:
                a = mid
            else:
                b = mid
    assert a**r <= k < (a + 1) ** r
    return a


class I:
    """Closed interval, endpoints integer multiples of 1/GRID."""

    def __init__(self, a=0):
        assert isinstance(a, (int, str, F))
        v = F(a) * GRID
        self.l, self.h = v // 1, -((-v) // 1)

    @classmethod
    def raw(cls, l, h):
        assert l <= h
        x = cls.__new__(cls)
        x.l, x.h = l, h
        return x

    def __neg__(self):
        return I.raw(-self.h, -self.l)

    def __add__(self, b):
        b = interval(b)
        return I.raw(self.l + b.l, self.h + b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-interval(b))

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        b = interval(b)
        w = (self.l * b.l, self.l * b.h, self.h * b.l, self.h * b.h)
        return I.raw(min(w) // GRID, -((-max(w)) // GRID))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = interval(b)
        assert b.l > 0
        return self * I.raw(GRID**2 // b.h, -((-(GRID**2)) // b.l))

    def __rtruediv__(self, b):
        return interval(b) / self

    def root(self, r=2):
        factor = GRID ** (r - 1)
        return I.raw(root_floor(self.l * factor, r), root_floor(self.h * factor, r) + 1)

    def __lt__(self, b):
        return self.h < interval(b).l

    def __gt__(self, b):
        return self.l > interval(b).h

    def inside(self, a, b):
        assert I(a) < self < I(b), (self, a, b)

    def __repr__(self):
        def fixed(t):
            n, d = divmod(abs(t), 10**13)
            return ("-" if t < 0 else "") + f"{n}.{d:013d}"

        d = GRID // 10**13
        return f"[{fixed(self.l // d)}, {fixed(-((-self.h) // d))}]"


def interval(v):
    return v if isinstance(v, I) else I(v)


Z = I("5.0393")
RT5 = I(5).root()


class Q:
    """Exact elements of Q(sqrt(5))."""

    def __init__(self, a=0, b=0):
        self.a, self.b = F(a), F(b)

    def key(self):
        return self.a, self.b

    def __eq__(self, y):
        return self.key() == field(y).key()

    def __add__(self, y):
        y = field(y)
        return Q(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-field(y))

    def __mul__(self, y):
        y = field(y)
        return Q(self.a * y.a + 5 * self.b * y.b, self.a * y.b + self.b * y.a)

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = field(y)
        return self * Q(y.a, -y.b) * (1 / (y.a * y.a - 5 * y.b * y.b))

    def __abs__(self):
        if self == 0:
            return self
        assert self.enclose() > 0 or self.enclose() < 0
        return self if self.enclose() > 0 else -self

    def enclose(self):
        return I(self.a) + RT5 * self.b


def field(x):
    return x if isinstance(x, Q) else Q(x)


def determinant(x, y, z):
    return sum(x[i] * (y[i - 2] * z[i - 1] - y[i - 1] * z[i - 2]) for i in range(3))


def directions():
    phi = Q(1, 1) / 2
    d = [(1, i, j) for i, j in product((1, -1), repeat=2)]
    for r, s in [(phi - 1, phi), (phi, Q(1))]:
        for sign in (1, -1):
            w = (0, r, sign * s)
            d.extend(w[i:] + w[:i] for i in range(3))
    return [tuple(map(field, v)) for v in d]


X, Y, BOTH = range(10), range(10, 16), range(16)
GROUPS = [X, Y]


def gaps(g):
    """Squared cosines between projected lines; no ordering of close angles."""
    ca2, cb2, cf2 = Q(7, 3) / 16, Q(23, 3) / 32, Q(3, 1) / 8
    for i in BOTH:

        def inner(j, k, i=i):
            return g[i][i] * g[j][k] - g[i][j] * g[i][k]

        def square(j, k):
            v = inner(j, k)
            return v * v / (inner(j, j) * inner(k, k))

        lines = []
        for j in BOTH:
            if i != j and not any(square(j, k) == 1 for k in lines):
                lines.append(j)
        assert all(j in X for j in lines)
        vals = [square(j, k) for j, k in combinations(lines, 2)]
        if i in X:
            assert len(lines) == 9
            assert vals.count(ca2) == 6 and vals.count(cb2) == 3
            assert all(z in (ca2, cb2) or z.enclose() < ca2.enclose() for z in vals)
        else:
            assert len(lines) == 5
            assert all(z == cf2 or z.enclose() < cf2.enclose() for z in vals)
    # b < a < 2b follows by comparing cosines.
    ca, cb = ca2.enclose().root(), cb2.enclose().root()
    assert 0 < ca < cb < 1 and ca > 2 * cb * cb - 1
    print("projected gaps per X: 12 a + 6 b; per Y: 10 f")


def positive_on_differences(matrix):
    """Interval Schur complements in a basis of the two zero-sum spaces."""
    basis = [(i, h[-1]) for h in GROUPS for i in h[:-1]]
    A = [
        [matrix[i][j] - matrix[i][b] - matrix[a][j] + matrix[a][b] for j, b in basis]
        for i, a in basis
    ]
    lower = GRID * 100
    for i in range(len(A)):
        assert A[i][i] > 0
        lower = min(lower, A[i][i].l)
        for j in range(i + 1, len(A)):
            ratio = A[j][i] / A[i][i]
            for k in range(i + 1, len(A)):
                A[j][k] = A[j][k] - ratio * A[i][k]
    return I.raw(lower, lower)


def geometry():
    v = directions()
    g = [[sum(a * b for a, b in zip(x, y)) for y in v] for x in v]
    assert all(g[i][i] == (3 if i in X else Q(5, 1) / 2) for i in BOTH)
    gaps(g)
    K = [[I(0) for _ in BOTH] for _ in BOTH]
    O = [[I(0) for _ in BOTH] for _ in BOTH]
    types = [set(), set()]
    rows = [[], []]
    for i, j in combinations(BOTH, 2):
        ij = g[i][i] * g[j][j]
        cross2 = ij - g[i][j] * g[i][j]
        k2 = cross2 / ij
        assert k2.enclose() > 0
        K[i][j] = K[j][i] = k2.enclose().root()
        outer = i in X and j in X and abs(g[i][j]) == 1
        if outer:
            O[i][j] = O[j][i] = K[i][j]
        row = []
        for h in GROUPS:
            detsum = sum(abs(determinant(v[i], v[j], v[k])) for k in h)
            row.append((detsum * detsum / (cross2 * g[h[0]][h[0]])).key())
        types[int(outer)].add(tuple(row))
    # Check exact row multisets for K and O on each pair of groups.
    for h in GROUPS:
        for p in GROUPS:

            def signature(i, p=p):
                return Counter(
                    ((g[i][j] * g[i][j] / (g[i][i] * g[j][j])).key(), O[i][j].l > 0)
                    for j in p
                )

            assert all(signature(i) == signature(h[0]) for i in h)
    for i, choices in enumerate(types):
        assert len(choices) == 1
        rows[i] = [Q(*pair).enclose().root() for pair in next(iter(choices))]
    for k, o in [(-1, 0), (F(-242, 100), -1), (F(-253, 100), 1)]:
        M = [[k * K[i][j] + o * O[i][j] for j in BOTH] for i in BOTH]
        print(
            "14 positive pivots for",
            k,
            "K +",
            o,
            "O, min lower",
            positive_on_differences(M),
        )

    def total(A, h, p):
        return sum(A[i][j] for i in h for j in p)

    T = total(K, X, X), 2 * total(K, X, Y), total(K, Y, Y)
    R = total(O, X, X)
    print("T coefficients", T, "R coefficient", R)
    print("d0, d1 endpoints", rows)
    stability(v, g, K, O, rows)
    return T, R, rows


def stability(v, g, K, O, rows):
    """Two linear matrix bounds and a polarized cubic volume estimate."""
    unit = [g[i][i].enclose().root() for i in BOTH]
    D = [[[I(0) for _ in BOTH] for _ in BOTH] for _ in BOTH]
    for i, j, k in combinations(BOTH, 3):
        x = abs(determinant(v[i], v[j], v[k])).enclose() / (unit[i] * unit[j] * unit[k])
        D[i][j][k] = D[j][i][k] = D[k][i][j] = D[i][k][j] = D[j][k][i] = D[k][j][i] = x

    def mat(f):
        return [[f(i, j) for j in BOTH] for i in BOTH]

    # Each expression checked only at the endpoints is affine in t.
    def matrices(t):
        d0, d1 = ((1 - t) * a + t * b for a, b in rows)
        W = mat(lambda i, j: d0 * K[i][j] + (d1 - d0) * O[i][j])
        nu = I("1.012") * d0
        A = mat(lambda i, j: nu * K[i][j] - I("1.29") * W[i][j])
        B = mat(lambda i, j: I("3.06") * nu * K[i][j] - 6 * W[i][j])
        return A, B

    def verify(label, checks):
        values = [positive_on_differences(M) for M in checks]
        print(
            label,
            len(values),
            "matrices, min pivot lower",
            min(values, key=lambda x: x.l),
        )

    verify("A", (matrices(t)[0] for t in [F(".6"), F(".75")]))
    cuts = list(map(F, [".75", ".80", ".83", ".85", ".87", ".91", "1"]))

    def ratios():
        for a, b in zip(cuts, cuts[1:]):
            r = 1 / (300 * (1 - a) ** 2)
            for t in (a, b):
                A, _ = matrices(t)
                yield mat(
                    lambda i, j: (
                        A[i][j] - (F(".55") * (1 if i in Y else -r) if i == j else 0)
                    )
                )

    verify("A with diagonal correction", ratios())

    def corners():
        # 10 x 6 choices of extreme deviations, no orbit reduction.
        for t in (cuts[0], cuts[-1]):
            _, B = matrices(t)
            for a, b in product(X, Y):
                y = [(1 - t) * (10 * (i == a) - 1) for i in X] + [
                    F(6 * (i == b) - 1, 2) for i in Y
                ]
                assert sum(y[:10]) == sum(y[10:]) == 0
                yield mat(
                    lambda i, j: B[i][j] - 2 * sum(D[i][j][k] * y[k] for k in BOTH)
                )

    verify("polarized volume", corners())
    verify(
        "uniform spectral lower",
        [mat(lambda i, j: -K[i][j] - (F(".36") if i == j else 0))],
    )

    # Scalar checks. Eliminate fractional powers by cubing nonnegative terms.
    c = F("1.02")
    for a, k in [(F(".78"), F("1.22")), (F(".95"), F("1.29"))]:
        assert (1 - c * k * (1 - a)) ** 3 > a**4
    assert F(".94") ** 3 > F(".78") * c**3
    assert 2 > (F("1.145") * c) ** 3
    for a in (F(".5"), F(".95")):
        assert (c * (F("1.012") * a - F(".020")) - (c - 1)) ** 3 > a**4
    print("PASS: scalar splits and coefficient 1/50")
    # The mixed-volume bound alone misses the desired comparison here.
    w = [F(1, 10)] * 10 + [F(9, 10)] * 6
    x = [a + F(b, 50) for a, b in zip(w, [3] * 4 + [-2] * 6 + [0] * 6)]

    def cubic(s, t):
        return sum(
            D[i][j][k] * s[i] * s[j] * t[k] for i, j, k in product(BOTH, repeat=3)
        )

    def quad(s):
        return sum(K[i][j] * s[i] * s[j] for i, j in product(BOTH, repeat=2))

    u, vv = cubic(x, w) / cubic(w, w), cubic(x, x) / cubic(w, w)
    ratio = quad(x) / quad(w)
    weak = ratio / (u * u * u * u).root(3)
    true = ratio / (vv * vv).root(3)
    weak.inside(".9999867", ".9999868")
    true.inside("1.0001258", "1.0001259")
    print("negative control t=.9, AF comparison, actual", weak, true)


def atan(t):
    assert 0 < t < I("0.5")
    u, val = -(t * t), I(0)
    for i in reversed(range(48)):
        val = u * val + F(1, 2 * i + 1)
    # 48 terms end with a negative term; next power <= 2^(-97).
    return t * val + I.raw(0, I(F(1, 97 * 2**97)).h)


NAMES = "ABFCDEUVR"
# Each pair represents c degrees + d*a.
ANGLES = [
    (180, -1),
    (120, 2),
    (144, 0),
    (0, 2),
    (60, -1),
    (120, -1),
    (216, -2),
    (156, 1),
    (90, 0),
]


def perimeters():
    ca = ((7 + 3 * RT5) / 16).root()
    sa = (1 - ca * ca).root()
    cb, cf = (1 + 3 * RT5) / 8, (1 + RT5) / 4
    sf = (1 - cf * cf).root()
    cc, sc = 2 * ca * ca - 1, 2 * sa * ca
    cd, sd = (ca + I(3).root() * sa) / 2, (I(3).root() * ca - sa) / 2
    ce = (I(3).root() * sa - ca) / 2
    cu, cv = -(cc * cf + sc * sf), -(cd * cf + sd * sf)
    pi = 16 * atan(I(1) / 5) - 4 * atan(I(1) / 239)
    a = 180 * atan(sa / ca) / pi
    a.inside("22.238756", "22.238757")
    cosines = [-ca, -cb, -cf, cc, cd, ce, cu, cv, I(0)]
    cost = [4 * ((1 + x) / (1 - x)).root() for x in cosines]
    p, q = sum(cost[3:6]).root(), (30 * cost[6] + 60 * cost[7]).root()
    p.inside("4.99705", "4.99706")
    q.inside("3.54723", "3.54724")
    print("a (degrees)", a, "p", p, "q", q)
    return cost, p, q


def enumerate_counts(exterior):
    # Integer bounds in millionths of a degree. Check any surviving candidate
    # by equality of both formal coefficients, not by a tolerance.
    steps = []
    for i, (c, d) in enumerate(ANGLES):
        if exterior:
            c, d = 180 - c, -d
        a = 10**6 * c + d * 22238756
        lo, hi = sorted((a, a + d))
        assert lo > 0
        steps.append((lo, hi, i, c, d))
    steps.sort(reverse=True)
    record = [0] * len(steps)
    turn = 360 * 10**6

    def recur(j, l, h, m, n):
        if j == len(steps):
            if l <= turn <= h:
                assert (m, n) == (360, 0)
                yield tuple(record)
            return
        a, b, i, c, d = steps[j]
        first = max(0, (turn - h + b - 1) // b) if j == len(steps) - 1 else 0
        for k in range(first, (turn - l) // a + 1):
            record[i] = k
            yield from recur(j + 1, l + a * k, h + b * k, m + c * k, n + d * k)

    return list(recur(0, 0, 0, 0, 0))


def scores(t):
    A, B, F0, C, D, E, U, V, _ = t
    return F(4 * C + 4 * D + E - 2 * A - 2 * B - 4 * F0, 9), F(U + V - F0, 90)


def prune(left, right, check):
    """Cover by closed intervals, recording number and greatest depth."""

    def visit(a, b, depth):
        assert depth <= 35, (a, b)
        if check(I.raw(I(a).l, I(b).h)):
            return 1, depth
        mid = (a + b) / 2
        nl, dl = visit(a, mid, depth + 1)
        nr, dr = visit(mid, b, depth + 1)
        return nl + nr, max(dl, dr)

    return visit(F(left), F(right), 0)


def used_lengths(l, m):
    """Bookkeeping at arbitrary common scale; exclusion of horizontal rims."""
    H, J = 40 * l + F(80, 3) * m, F(2, 3) * m
    stock = [120 * l, 60 * l, 60 * m, H, H, H, 30 * J, 60 * J, 0]
    allocation = [
        ("AAC", H - 30 * J),
        ("ABD", H - 60 * J),
        ("BEE", H / 2),
        ("FCU", 30 * J),
        ("FDV", 60 * J),
    ]
    for row, amount in allocation:
        for i, name in enumerate(NAMES):
            stock[i] -= amount * row.count(name)
    assert not any(stock)
    return min(amount for _, amount in allocation)


def check_lists(cost, p, q):
    assert used_lengths(40, 9) > 0
    assert used_lengths(1, 0) == used_lengths(1, 3) == 0
    assert used_lengths(1, 4) < 0  # The displayed allocation cannot be extended.
    print("allocation 40:9, endpoints 1:0 and 1:3, negative at 1:4")
    rows = enumerate_counts(False)
    labels = sorted("".join(c * k for c, k in zip(NAMES, t)) for t in rows)
    assert labels == sorted(
        [
            "AAC",
            "ABD",
            "ACCDDD",
            "BCDDDD",
            "BEE",
            "FCU",
            "FDV",
            "CCCDDDDDD",
            "CCDDEE",
            "CDERR",
            "RRRR",
        ]
    )
    assert all(scores(t)[0] >= 0 and scores(t)[1] == 0 for t in rows)
    print("turns", len(rows), *labels)
    poly = enumerate_counts(True)
    assert len(poly) == 1797
    main = (0, 0, 0, 1, 1, 1, 0, 0, 0)
    aux = (0, 0, 0, 0, 0, 0, 30, 60, 0)
    assert main in poly and aux in poly
    npos = 0
    for t in poly:
        s, z = scores(t)
        assert z <= 1
        if t == main:
            assert (s, z) == (1, 0)
            continue
        assert s <= 4 * z
        if t == aux:
            assert (s, z) == (0, 1)
            continue  # perimeter exactly q for the tangential base
        b = sum(k * v for k, v in zip(t, cost)).root() - 5 * I(max(s, 0)).root() / 6
        if s > 0:
            npos += 1
            assert z <= F(7, 9) and b > I("3.31")
        else:
            assert b > I("3.54")
        assert b > q * I(max(z, 0)).root() + I(".1")
    print("base multisets", len(poly), "non-main with positive s", npos)
    for base, slope, real in [
        ("3.31", ".18", (14 * q + I(2) / 196 - Z) / 196 * 7 / 9),
        ("3.54", ".23", (14 * q + I(2) / 196 - Z) / 196),
        ("4.99", ".34", (14 * p + I(2) / 196 - Z) / 196),
    ]:
        assert real < I(slope)
        assert 2 * I(base) - Z - 4 * I(slope) > I(".03")

        def small(x, base=base, slope=slope):
            return 2 + x * x * (I(base) * x - Z - I(".03") - I(slope) * x * x) > 0

        print("small heights", base, slope, "leaves,depth", prune(0, 2, small))


def envelope(p, v):
    assert v.l >= 0

    def one(x):
        if x.h <= 196 * GRID:
            return x * (14 * p + I(2) / 196 - Z) / 196
        assert x.l >= 196 * GRID
        return p * x.root() + 2 / x - Z

    return I.raw(one(I.raw(v.l, v.l)).l, one(I.raw(v.h, v.h)).h)


def raw(data, t):
    (a, b, c), r, ((e0, e1), (o0, o1)) = data
    w = 1 - t
    T = a * w * w + b * t * w + c * t * t
    R = r * w * w
    e, o = e0 * w + e1 * t, o0 * w + o1 * t
    V = (e * T + (o - e) * R) / 6
    return T, R, e, o, V


def symmetric(data, t):
    T, _, _, _, V = raw(data, t)
    L = V.root(3)
    l, m = (1 - t) / L, t / L
    return T / (L * L), 40 * l + 80 * m / 3, 2 * m / 3, l, m


def centered(data, t):
    """Enclose S, h, j by the mean value theorem, including endpoints."""
    (a, b, c), r, ((e0, e1), (o0, o1)) = data
    T, R, e, o, V = raw(data, t)
    if V.l <= 0:
        return None
    L = V.root(3)
    dt = -2 * a * (1 - t) + b * (1 - 2 * t) + 2 * c * t
    dr = -2 * r * (1 - t)
    dv = ((e1 - e0) * T + e * dt + (o1 - o0 - e1 + e0) * R + (o - e) * dr) / 6
    d = dv / (3 * V)
    mid = (t.l + t.h) // 2
    u = I.raw(mid, mid)
    S, h, j, _, _ = symmetric(data, u)
    S = S + (t - u) * (dt - 2 * T * d) / (L * L)
    h = h + (t - u) * (-I(40) / 3 - (40 - 40 * t / 3) * d) / L
    j = j + (t - u) * 2 * (1 - t * d) / (3 * L)
    return S, h, I.raw(max(j.l, 0), j.h)


def check_range(data, p, q):
    def small(t):
        _, _, e, o, V = raw(data, t)
        if not (V > 0 and o / e - I(1) > I("-.023") and o / e - I(1) < I(".054")):
            return False
        S, h, j = centered(data, t)
        n = 16325
        return h > 0 and S + (envelope(p, n * h) + envelope(q, n * j)) / n > Z + I(
            ".000002"
        )

    def critical(t, margin="-.0000015"):
        if raw(data, t)[-1].l <= 0:
            return False
        S, h, j = centered(data, t)
        n = 16326
        return h > 0 and S + (envelope(p, n * h) + envelope(q, n * j)) / n > Z + I(
            margin
        )

    def large(t):
        T, R, e, o, V = raw(data, t)
        if not (
            V > 0 and o > e and o / e < I("1.145") and (o - e) * R / (e * T) < I(".012")
        ):
            return False
        S, h, j = centered(data, t)
        return S > I("4.949") and h > I("10.6") and j > I(".13")

    print("t <= .6 leaves,depth", prune(0, F(3, 5), small))
    print("critical leaves,depth", prune(0, F(3, 5), critical))
    for a, b in [(0, F(".16")), (F(".21"), F(".6"))]:
        print("outside", a, b, prune(a, b, lambda t: critical(t, 0)))
    print("t >= .6 leaves,depth", prune(F(3, 5), 1, large))
    n = 16326
    assert (
        I(".992") * I("4.949")
        + (envelope(p, I("10.6") * n) + envelope(q, I(".13") * n)) / n
        > Z
    )
    S0, h0, j0, _, _ = symmetric(data, I(0))
    S0.inside("4.9213226963", "4.9213226964")
    assert j0.l == j0.h == 0 and S0 + envelope(p, h0 * 16327) / 16327 > Z
    print("ten directions", S0)
    for N in (18107, 18108):
        y = (N * S0 + p * (N * h0).root() + 2 / (N * h0)) / (N + 1)
        assert y > Z if N == 18107 else y < Z
        print("control", N + 1, y)


def sharp(data, p, q):
    """Stationarity and strict convexity for the first feasible cell count."""
    n = 16326

    def derivatives(t):
        (a, b, c), r, ((e0, e1), (o0, o1)) = data
        T, R, e, o, V = raw(data, t)
        L = V.root(3)
        Tp = -2 * a * (1 - t) + b * (1 - 2 * t) + 2 * c * t
        Tpp = 2 * (a - b + c)
        Rp = -2 * r * (1 - t)
        ep, op = e1 - e0, o1 - o0
        Vp = (ep * T + e * Tp + (op - ep) * R + (o - e) * Rp) / 6
        Vpp = (2 * ep * Tp + e * Tpp + 2 * (op - ep) * Rp + 2 * (o - e) * r) / 6
        d = Vp / (3 * V)
        dp = Vpp / (3 * V) - 3 * d * d
        first = (Tp - 2 * d * T) / (L * L)
        second = (Tpp - 4 * d * Tp + (4 * d * d - 2 * dp) * T) / (L * L)
        for b0, b1, per in [(40, -I(40) / 3, p), (0, I(2) / 3, q)]:
            B = b0 + b1 * t
            y = n * B / L
            assert y > 196
            s1 = (b1 - d * B) / L
            s2 = ((d * d - dp) * B - 2 * d * b1) / L
            a1 = per / (2 * y.root()) - 2 / (y * y)
            a2 = -per / (4 * y * y.root()) + 4 / (y * y * y)
            first += a1 * s1
            second += a1 * s2 + n * a2 * s1 * s1
        return first, second

    lo, hi = F(".16"), F(".21")
    print(
        "strict convexity leaves,depth",
        prune(lo, hi, lambda t: derivatives(t)[1] > I(".3")),
    )
    assert derivatives(I(lo))[0] < 0 < derivatives(I(hi))[0]
    for _ in range(64):
        mid = (lo + hi) / 2
        first = derivatives(I(mid))[0]
        if first > 0:
            hi = mid
        else:
            assert first < 0
            lo = mid
    t = I.raw(I(lo).l, I(hi).h)
    S, h, j = centered(data, t)
    mean = (n * S + envelope(p, n * h) + envelope(q, n * j) + 2 * Z) / (n + 2)
    t.inside(".1835883717187", ".1835883717188")
    mean.inside("5.0392987095724", "5.0392987095725")
    print("optimal t, mean", t, mean)
    total = (Z - mean) * (n + 2)
    assert total < I(".021071")
    best = (mean * (n + 2) - 2 * Z) / n

    def away(interval):
        if raw(data, interval)[-1].l <= 0:
            return False
        S, h, j = centered(data, interval)
        d = interval - t
        return (
            h > 0
            and S + (envelope(p, n * h) + envelope(q, n * j)) / n
            > best + I(".15") * d * d
        )

    for a, b in [(0, F(".16")), (F(".21"), 1)]:
        print("quadratic growth", a, b, prune(a, b, away))
    (a, b, c), _, coeff = data
    assert max(a.h, b.h // 2 + 1, c.h) < 77 * GRID and all(
        x < I("4.9") for pair in coeff for x in pair
    )
    assert F("4.835") * F(".36") / 3850 > F(".00045")
    rms = (total / (n * I(".15"))).root()
    corr = (total / (16 * n * I(".00045"))).root()
    assert rms < I(".003") and corr < I(".0134")
    assert t + (total / I(".15")).root() < I(".56")
    assert t - rms > I(".18")
    assert n * F(".18") / 6 > 489
    assert total < I(".001") * I(489).root()
    assert (total + I(2) / (7 * n)) / p < I(".00423")
    assert ((n + 2) * Z - n * I("4.835")) / p < 672
    assert 2 * 672 * F(".00423") < F("5.7")
    print("total margin and RMS bounds", total, rms, corr)


def construction(data, p, q):
    S, h, j, l, m = symmetric(data, I(9) / 49)
    print("ratio 40:9, unit edge lengths", l, m)
    print("S, h, j", S, h, j)
    assert h > 0 and j > 0 and (Z - S) * 16326 > 2 * Z
    for N in (16325, 16326):
        H, J = N * h, N * j
        costs = p * H.root() + 2 / H, q * J.root() + 2 / J
        mean = (N * S + sum(costs)) / (N + 2)
        print("N, H, J", N, H, J)
        print("areas, mean", *costs, mean)
        if N == 16325:
            mean.inside("5.0393026583345", "5.0393026583346")
        else:
            mean.inside("5.0392987113285", "5.0392987113286")
            lower = S + (envelope(p, H) + envelope(q, J)) / N
            assert lower < Z


if __name__ == "__main__":
    values = geometry()
    cots, p_main, p_aux = perimeters()
    check_lists(cots, p_main, p_aux)
    check_range(values, p_main, p_aux)
    construction(values, p_main, p_aux)
    sharp(values, p_main, p_aux)
    print("PASS: first strict crossing in the stated class at 16326 + 2")
