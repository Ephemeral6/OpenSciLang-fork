"""Exact nearest-neighbor sensitivity over nonnegative weights summing to 1."""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, lcm

TRI = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
WEIGHTS = {"equal": (1, 1, 1), "noPbRatios": (0, 1, 1),
           "noSn": (1, 0, 1), "noElements": (1, 1, 0)}


def rank2(column):
    counts = defaultdict(int)
    for x in column:
        counts[x] += 1
    base = 0
    ranks = {}
    for x, count in sorted(counts.items()):
        ranks[x] = 2*base + 1 + count
        base += count
    return [ranks[x] for x in column]


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def planes(rows, blocks):
    # Distances proportional to the mean absolute midrank gaps, same factor across blocks.
    scale = lcm(*map(len, blocks))
    columns = {c: rank2([r[c] for r in rows]) for block in blocks for c in block}
    for i in range(len(rows)):
        groups = defaultdict(list)
        for j in range(len(rows)):
            if i == j:
                continue
            ds = tuple(sum(abs(columns[c][i]-columns[c][j]) for c in block)
                       * (scale//len(block)) for block in blocks)
            groups[ds].append(j)
        yield dict(groups)


def clip(poly, u):
    """Intersect with dot(weight,u) <= 0. Integer triples are homogeneous barycentrics."""
    result = []
    a = poly[-1]
    fa = dot(a, u)
    for b in poly:
        fb = dot(b, u)
        if fa*fb < 0:
            v = tuple(abs(fb)*x+abs(fa)*y for x, y in zip(a, b))
            z = gcd(*v)
            result.append(tuple(x//z for x in v))
        if fb <= 0:
            result.append(b)
        a, fa = b, fb
    return result


def share(poly):
    # Oriented double area in (w_Pb, w_Sn). Whole triangle has double area 1.
    return sum((F(a[0]*b[1]-a[1]*b[0], sum(a)*sum(b))
                for a, b in zip(poly, poly[1:]+poly[:1])), F(0))


def cells(neighbors):
    # One cell per distinct plane. Intersections on lines or points have area zero.
    total = F(0)
    for d, js in neighbors.items():
        poly = TRI
        for e in neighbors:
            if d == e:
                continue
            poly = clip(poly, (d[0]-e[0], d[1]-e[1], d[2]-e[2]))
            if len(poly) < 3:
                break
        if len(poly) >= 3:
            a = share(poly)
            assert a >= 0
            if a:
                total += a
                yield js, poly, a
    assert total == 1


def best(neighbors, weights):
    val = min(dot(weights, d) for d in neighbors)
    return sorted(j for d, js in neighbors.items() if dot(weights, d) == val for j in js)


def label(rows, i, js):
    matches = {rows[j]["B"] == rows[i]["B"] for j in js}
    return "T" if len(matches) == 2 else "S" if True in matches else "D"


def controls():
    assert rank2([8, 2, 2, 4]) == [8, 3, 3, 6]
    assert share(TRI) == 1
    assert share(clip(TRI, (1, 1, 1))) == 0
    assert share(clip(TRI, (-1, 1, 1))) == F(1, 4)
    assert share(clip(TRI, (0, 1, 1))) == 0
    assert list(cells({(0, 0, 0): [1], (1, 1, 1): [2]}))[0][2] == 1
    ties = {(1, 0, 0): [1, 2], (0, 1, 0): [3]}
    assert best(ties, (1, 1, 1)) == [1, 2, 3]
    assert [a for _, _, a in cells(ties)] == [F(1, 2)] * 2
    assert label([{"B": x} for x in ("a", "a", "b")], 0, [1, 2]) == "T"
