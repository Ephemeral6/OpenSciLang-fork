"""Upper bounds on possible agreements from integer supporting prices.
Uses personal quotas internally. Only language totals leave the process.
"""
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np

from localstudy import EDGES, geometry

SCALE = 1000000


def build(x, rule, edges=EDGES, shape=None, match_cuts=True, stars=False):
    """Each unit decision fills one output chip using one word or one old token."""
    mode, radius, axis = rule
    assert mode in ("M", "S")
    near = geometry(int(radius), axis) if shape is None else shape
    m, n = len(x), len(x[0])
    h = list(map(Counter, zip(*x)))
    demand = []
    origins, dest, slot, spare = [], [], [], []
    choices = []
    for r, row in enumerate(x):
        amounts = Counter(row) if mode == "S" else {i: 1 for i in range(n)}
        org = {t: len(demand)+j for j, t in enumerate(amounts)}
        demand.extend(amounts.values())
        for i in range(n):
            byword = defaultdict(dict)
            for old in near[i]:
                t = row[old]
                if t not in h[i]:
                    continue
                a = old if mode == "M" else t
                if a not in byword[t]:
                    q = len(origins)
                    origins.append(org[a])
                    dest.append(r*n+i)
                    slot.append((i, t))
                    byword[t][a] = q
            assert row[i] in byword
            choices.append(byword)
    for i, col in enumerate(h):
        entry = {t: len(demand)+j for j, t in enumerate(sorted(col))}
        demand.extend(col[t] for t in sorted(col))
        spare.append(entry)
    tokens = np.array(origins, dtype=np.int32)
    chips = np.array([spare[i][t] for i, t in slot], dtype=np.int32)
    sites = np.array(dest, dtype=np.int32)
    rhs = np.array(demand + [1]*(m*n), dtype=np.int64)
    # One variable per possible agreement and one inequality per charging option.
    # A real agreement consumes an endpoint of each type. For an origin shared
    # by the two endpoints, it must also consume an origin other than that one.
    bound_row, bound_col, y_index, segs = [], [], [], []
    joint = defaultdict(list)
    for r in range(m):
        for u, v in edges:
            l, b = choices[r*n+u], choices[r*n+v]
            for t in sorted(l.keys() & b.keys()):
                left, right = l[t], b[t]
                options = [tuple(left.values()), tuple(right.values())]
                if mode == "M" and match_cuts:
                    for a in sorted(left.keys() & right.keys()):
                        options.append(tuple(q for side in (left, right)
                                             for g, q in side.items() if g != a))
                if not all(options):
                    continue
                segs.append(len(y_index))
                for option in options:
                    bound_row.extend([len(y_index)]*len(option))
                    bound_col.extend(option)
                    y_index.append(len(segs)-1)
                if stars:
                    joint[(r*n+u, t)].append((len(segs)-1, set(right)))
                    joint[(r*n+v, t)].append((len(segs)-1, set(left)))

    # Cover several incident agreements together. A token used at the
    # center cannot also serve a neighbor, and origins must be distinct.
    ag_rows = list(range(len(y_index)))
    rows = len(y_index)
    if stars:
        assert mode == "M"
        for (site, t), sides in joint.items():
            mid = choices[site][t]
            for size in range(2, len(sides)+1):
                for subset in combinations(sides, size):
                    union = set.union(*(s for j, s in subset))
                    if len(union) > size or (len(union) == size and not union.intersection(mid)):
                        continue
                    for origin, col in mid.items():
                        count = min(size, len(union)-int(origin in union))
                        bound_row.extend([rows]*count)
                        bound_col.extend([col]*count)
                    for j, _ in subset:
                        ag_rows.append(rows)
                        y_index.append(j)
                    rows += 1
    meta = (tokens, chips, sites, m*n, np.array(bound_row, dtype=np.int32),
            np.array(bound_col, dtype=np.int32), np.array(segs, dtype=int), len(demand))
    return rhs, meta, rows, np.array(ag_rows, dtype=np.int32), np.array(y_index, dtype=np.int32)
