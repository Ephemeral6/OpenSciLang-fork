"""Check a price vector by enumeration, without LP software or floating point."""
from collections import Counter
from itertools import product


def check(h, scale, prices, paths=()):
    assert len(h) == 320 and scale > 0
    m = sum(h[0].values())
    assert all(sum(x.values()) == m for x in h)
    labels = [sorted(col, key=lambda x: (-col[x], x)) for col in h]
    stream = iter(prices)
    shared = {}
    multiplicity = Counter()
    value = 0
    size = 0
    correction = 0
    # Charge each path transition to the first incident triangle.
    charge = {}
    for price, chain in paths:
        assert type(price) is int and price > 0 and len(chain) >= 2
        assert chain[0][:2] == chain[-1][:2] and chain[0][2] != chain[-1][2]
        assert all(0 <= i < 320 and 0 <= r < len(labels[i]) and bit in (0, 1)
                   for i, r, bit in chain)
        value += price*m
        for (i, a, flip), (j, b, other) in zip(chain, chain[1:]):
            assert i != j
            if i > j:
                i, j, a, b = j, i, b, a
            matrix_cost = charge.setdefault((i, j), Counter())
            for r, x in enumerate(labels[i]):
                for s, y in enumerate(labels[j]):
                    if ((a == r) ^ flip) != ((s == b) ^ other):
                        matrix_cost[x, y] += price

    def matrix(i, j, exterior):
        u, v = sorted((i, j))
        if exterior:
            z = {}
        elif (u, v) in shared:
            z = {t: -p for t, p in shared.pop((u, v)).items()}
        else:
            z = {(x, y): next(stream) for x in labels[u][1:] for y in labels[v][1:]}
            shared[u, v] = z
        if (u, v) in charge:
            z = z.copy()
            for pair, fee in charge.pop((u, v)).items():
                z[pair] = z.get(pair, 0)+fee
        return z if i < j else {(y, x): p for (x, y), p in z.items()}

    for r in range(7):
        for c in range(40):
            a, b = r*40+c, r*40+(c+1) % 40
            d, e = a+40, b+40
            na, nb, nd, ne = [len(h[u]) for u in (a, b, d, e)]
            if na*ne*(nb+nd) <= nb*nd*(na+ne):
                pieces = [(a, b, e), (a, d, e)]
            else:
                pieces = [(b, e, d), (b, a, d)]
            for i, j, k in pieces:
                single = []
                for u in (i, j, k):
                    v = {x: next(stream) for x in labels[u]}
                    value += sum(h[u][x]*p for x, p in v.items())
                    single.append(v)
                weights = []
                for u, v in ((i, j), (j, k)):
                    edge = tuple(sorted((u, v)))
                    boundary = u//40 == v//40 and u//40 in (0, 7)
                    weights.append(2 if boundary else 1)
                    multiplicity[edge] += weights[-1]
                ab = matrix(i, j, weights[0] == 2)
                bc = matrix(j, k, weights[1] == 2)
                ac = matrix(i, k, False)
                p, q, t = single
                worst = None
                for x, y, z in product(p, q, t):
                    price = (p[x]+q[y]+t[z]+ab.get((x, y), 0)
                             +bc.get((y, z), 0)+ac.get((x, z), 0))
                    cost = scale*(weights[0]*(x != y)+weights[1]*(y != z))
                    slack = cost-price
                    worst = slack if worst is None else min(worst, slack)
                    size += 1
                correction += m*worst
    assert not shared and not charge and next(stream, None) is None
    assert len(multiplicity) == 600 and set(multiplicity.values()) == {2}
    numerator = value+correction
    return -(-numerator//(2*scale)), size, numerator, correction


def parse(text):
    data = iter(map(int, text.split()))
    for k in data:
        count, scale = next(data), next(data)
        assert count > 0 and scale > 0
        yield k, scale, [next(data) for _ in range(count)]
