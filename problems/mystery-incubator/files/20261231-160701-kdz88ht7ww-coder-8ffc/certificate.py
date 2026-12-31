"""Exact bounds for Garland et al. (2011), Fig. 1, doi:10.1016/j.cub.2011.03.019.
Run python certificate.py with Python 3.10+ and assertions enabled.
Rows 1998-2008, columns East Australia to French Polynesia in figure order.
Legend order: agpdbcrsyhl. A dash is missing. Each letter denotes one type.
"""
from fractions import Fraction
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run without -O so that all certificate checks execute.")

G = """a a a - p p
a a a - - a
d a ag - - -
d d gd - ag ag
b b b - - -
r b b b b -
r br - b b b
s r - r b br
y s s s s br
h y y - yc cs
l h h - c c"""
grid = {(t, i): None if word == "-" else frozenset(word)
        for t, row in enumerate(G.splitlines()) for i, word in enumerate(row.split())}
gaps = [v for v, x in grid.items() if x is None]
pairs = [((t, i), (t+1, j), (t, j), (t+1, i))
         for t in range(10) for i, j in combinations(range(6), 2)]


def J(x, y):
    return Fraction(len(x & y), len(x | y))


def score(data, cases):
    return sum(J(data[a], data[b]) - J(data[c], data[d]) for a, b, c, d in cases)


def split_terms():
    fixed = Fraction(0)
    local = {v: [] for v in gaps}
    edges = []
    for a, b, c, d in pairs:
        for u, v, s in [(a, b, 1), (c, d, -1)]:
            x, y = grid[u], grid[v]
            if x and y:
                fixed += s * J(x, y)
            elif x or y:
                local[v if x else u].append((x or y, s))
            else:
                edges.append((u, v, s))
    edges.sort()  # earlier cell first, then later cell, both in row-major order
    return fixed, local, edges


def local_minimum(terms, witness):
    """Prove that no nonempty finite set scores below the proposed witness."""
    m = sum(s * J(witness, y) for y, s in terms)
    assert m <= 0
    support = sorted(set().union(*(y for y, s in terms)))
    for n in range(len(support) + 1):
        for subset in combinations(support, n):
            T = set(subset)
            A = B = 0
            for y, s in terms:
                h = len(T & y)
                if h == len(y):
                    A += s * h
                elif h:
                    assert len(y) - h == 1
                    B += s * h

            # Extra types affect only k. Clear denominators in A/k + B/(k+1) >= m.
            def q(k):
                return A * (k + 1) + B * k - m * k * (k + 1)

            k = max(1, n)
            while q(k + 1) < q(k):
                assert m < 0  # a decreasing linear function would fail
                k += 1
            assert q(k) >= 0  # forward differences are nondecreasing
    return m


def certify(sign, anchors, words, expected):
    fixed, local, edges = split_terms()
    assert fixed == Fraction(79, 2) and len(edges) == 12
    proposed = dict(zip(gaps, map(frozenset, words.split()), strict=True))
    assert all(1 <= len(x) <= 2 and x <= set("agpdbcrsyhl") for x in proposed.values())
    offset = sign * fixed
    terms = {v: [(y, sign*s) for y, s in local[v]] for v in gaps}
    for (u, v, s), letter in zip(edges, anchors, strict=True):
        e = sign * s
        if letter == "-":
            offset += min(0, e)
        else:
            # e J(u,v) >= J(u,H) + e J(v,H) - 1 by Jaccard distance.
            if letter.isupper():
                u, v = v, u
            H = {letter.lower()}
            offset -= 1
            terms[u].append((H, 1))
            terms[v].append((H, e))
    minima = [local_minimum(terms[v], proposed[v]) for v in gaps]
    bound = sign * (offset + sum(minima))
    assert score(grid | proposed, pairs) == bound == expected * len(pairs)
    print("offset", offset, "local minima", *minima)
    print("minimum" if sign == 1 else "maximum", bound, bound / len(pairs),
          "hypothetical witness", words)


if __name__ == "__main__":
    assert len(grid) == 66 and len(gaps) == 15 and len(pairs) == 150
    complete = [p for p in pairs if all(grid[v] for v in p)]
    total = score(grid, complete)
    assert (total, len(complete)) == (25, 64)
    print("complete cases", len(complete), "sum", total, "mean", total / len(complete))
    print("gap order", *(f"{1998+t}/{i+1}" for t, i in gaps))
    print("edges", *((gaps.index(u)+1, gaps.index(v)+1, s) for u, v, s in split_terms()[2]))
    certify(1, "---DddBbb--S", "a p d d d dg b ag b b r s b h cs", Fraction(11, 180))
    certify(-1, "A--aAaa--dd-", "p a a ag a a d d d d d br r c y", Fraction(433, 900))

    # Hypothetical sensitivity check. These additions are not observations.
    lower = grid | dict(zip(gaps, map(frozenset, "a p d d d dg b ag b b r s b h cs".split()), strict=True))
    changed = lower.copy()
    for year, column, letter in [(1999,6,"d"), (2002,1,"g"), (2005,1,"b"), (2007,1,"s")]:
        key = year-1998, column-1
        assert grid[key] and len(grid[key]) == 1 and letter not in grid[key]
        changed[key] = grid[key] | {letter}
    value = score(changed, pairs)
    assert value == Fraction(-11,6)
    print("hypothetical four-cell sensitivity", value, value / len(pairs))