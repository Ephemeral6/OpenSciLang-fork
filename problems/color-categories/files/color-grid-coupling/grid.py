"""World Color Survey, full chromatic chart. Input data are not redistributed."""
from collections import Counter
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT/"color-switch-counts"))
sys.path.insert(0, str(ROOT/"color-four-chip-cycle"))
from wcs import parse_archive, POSITIONS
from four import minimum

N = len(POSITIONS)
EDGES = [(i, i//40*40 + (i+1) % 40) for i in range(N)]
EDGES += [(i, i+40) for i in range(N-40)]
SQUARES = [(i, j, j+40, i+40) for i, j in EDGES[:N-40]]
assert N == 320 and len(EDGES) == 600 and len(SQUARES) == 280


def survey(path, selected=range(1, 111), relaxed=False):
    for k, name, stats, table in parse_archive(path, selected, relaxed):
        people = sorted(set.intersection(*(set(table[v]) for v in POSITIONS)))
        answers = [[table[v][s] for s in people] for v in POSITIONS]
        h = [Counter(col) for col in answers]
        observed = sum(cost(answers[i], answers[j]) for i, j in EDGES)
        yield k, name, stats, len(people), h, observed


def cost(a, b):
    assert len(a) == len(b)
    return sum(x != y for x, y in zip(a, b))


def tv(a, b):
    return sum((a-b).values())


def packing(h):
    """Maximum weight of elementary squares with no shared edge.
    One mask per hue column, independent-set DP with explicit periodic closure.
    """
    g = [minimum([h[v] for v in sq])[1] for sq in SQUARES]
    cols = []
    for c in range(40):
        weight = [g[r*40+c] for r in range(7)]
        allowed = sum((w > 0) << i for i, w in enumerate(weight))
        cols.append({m: sum(w for i, w in enumerate(weight) if m >> i & 1)
                     for m in range(128) if not (m & ~allowed or m & (m << 1))})
    best = (-1, [])
    for first, w in cols[0].items():
        layer = {first: (w, [first])}
        for col in cols[1:]:
            layer = {m: max((score + w, path+[m]) for prev, (score, path) in layer.items()
                            if m & prev == 0) for m, w in col.items()
                     if any(m & prev == 0 for prev in layer)}
        best = max(best, *(val for m, val in layer.items() if not m & first))
    score, path = best
    chosen = [40*r+c for c, m in enumerate(path) for r in range(7) if m >> r & 1]
    unique = {tuple(sorted((sq[i-1], sq[i]))) for t in chosen for sq in [SQUARES[t]] for i in range(4)}
    assert len(unique) == 4*len(chosen) and score == sum(g[t] for t in chosen)
    return sum(g), score, chosen


def baseline(h):
    return sum(tv(h[i], h[j]) for i, j in EDGES)
