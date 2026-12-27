"""Triangulate the cylinder, minimizing the number of states of each split."""
from collections import Counter
from grid import EDGES, SQUARES


def triangulate(h):
    v = [sorted(c, key=lambda t: (-c[t], t)) for c in h]
    n = list(map(len, v))
    tris = []
    for a, b, c, d in SQUARES:
        if n[a]*n[c]*(n[b]+n[d]) > n[b]*n[d]*(n[a]+n[c]):
            a, b, c, d = b, c, d, a
        tris.extend([(a, b, c), (a, d, c)])
    occ = Counter(tuple(sorted(e)) for a, b, c in tris for e in ((a, b), (b, c)))
    assert set(occ) == {tuple(sorted(e)) for e in EDGES}
    return v, tris, occ
