"""Exact minimum number of changes along a four-cycle of categorical margins.
Standard library only. Columns are given in cyclic order. Rows of the output
are synthetic assignments, not inferred survey respondents.
"""
from collections import Counter
from itertools import zip_longest

V = range(4)


def remove_constants(margins):
    if len(margins) != 4:
        raise ValueError("Expected four histograms")
    a = [Counter(c) for c in margins]
    n = sum(a[0].values())
    if any(sum(c.values()) != n or None in c or
           any(type(x) is not int or x < 0 for x in c.values()) for c in a):
        raise ValueError("Need equal totals, nonnegative integer counts and no None label")
    common = a[0] & a[1] & a[2] & a[3]
    return common, [c-common for c in a], n-sum(common.values())


def statistics4(margins):
    common, a, n = remove_constants(margins)
    edge = [a[i] & a[(i+1) % 4] for i in V]
    e = [sum(t.values()) for t in edge]
    lower = [edge[i-1] + edge[i] - a[i] for i in V]
    upper = [edge[i-1] & edge[i] for i in V]
    lo = [sum(t.values()) for t in lower]
    hi = [sum(t.values()) for t in upper]
    c = [n-e[i-1]-e[i] for i in V]
    global_bound = sum(e)-2*n
    side = [lo[(i+2) % 4]-hi[i]-c[i] for i in V]
    extra = max(0, global_bound, *side)
    return 4*n-sum(e), extra, global_bound, side, (common, a, n, edge, lower, upper, lo, hi, c)


def minimum(margins):
    """Return (sum of separate edge minima, extra changes required by closure)."""
    return statistics4(margins)[:2]


def desired_totals(lo, hi, c, extra):
    targets = [0]*4
    for i, j in [(0, 2), (1, 3)]:
        # delta = T_j - T_i, chosen as the least feasible integer.
        delta = max(lo[j]-hi[i], -c[j]-extra)
        assert delta <= min(hi[j]-lo[i], c[i]+extra)
        targets[i] = max(lo[i], lo[j]-delta)
        targets[j] = targets[i]+delta
    return targets


def cost(rows):
    return sum(r[i-1] != r[i] for r in rows for i in V)


def witness(margins):
    base, extra, _, _, data = statistics4(margins)
    common, a, n, edge, lower, upper, lo, hi, c = data
    target = desired_totals(lo, hi, c, extra)
    # Runs of length 3 are indexed by their center, length 2 by their start.
    triple = []
    single = []
    for i in V:
        t = lower[i].copy()
        need = target[i]-lo[i]
        for label, cap in (upper[i]-lower[i]).items():
            take = min(cap, need)
            if take:
                t[label] += take
                need -= take
        assert need == 0
        triple.append(t)
        s = a[i].copy()
        s.update(t)
        s.subtract(edge[i-1])
        s.subtract(edge[i])
        assert all(v >= 0 for v in s.values())
        single.append(list(s.elements()))
    double = []
    for i in V:
        z = edge[i].copy()
        z.subtract(triple[i])
        z.subtract(triple[(i+1) % 4])
        assert all(v >= 0 for v in z.values())
        double.append(list(z.elements()))
    triple = [list(t.elements()) for t in triple]

    # Split a triple facing an overloaded vertex. Its freed end relieves a
    # second vertex from the other opposite pair when both still need help.
    for _ in range(extra):
        q = [len(triple[(i+2) % 4])-len(single[i]) for i in V]
        v = max(V, key=q.__getitem__)
        assert q[v] > 0
        w = max(((v+1) % 4, (v-1) % 4), key=q.__getitem__)
        center = (v+2) % 4
        label = triple[center].pop()
        single[w].append(label)
        start = center if w == (center-1) % 4 else (center-1) % 4
        double[start].append(label)

    rows = [[label]*4 for label in common.elements()]
    for i in V:
        for label in triple[i]:
            row = [label]*4
            v = (i+2) % 4
            row[v] = single[v].pop()
            rows.append(row)
    for i in (0, 1):
        for x, y in zip_longest(double[i], double[i+2]):
            row = [None]*4
            for j, label in [(i, x), (i+2, y)]:
                if label is not None:
                    row[j] = row[(j+1) % 4] = label
            rows.append([row[j] if row[j] is not None else single[j].pop() for j in V])
    while single[0]:
        rows.append([s.pop() for s in single])
    assert not any(single)
    assert all(Counter(row[i] for row in rows) == +Counter(margins[i]) for i in V)
    assert cost(rows) == base+extra
    return rows


if __name__ == "__main__":
    for example in [("AB", "BC", "CA", "CA"), ("AA", "AB", "BB", "AB")]:
        a = [Counter(s) for s in example]
        print(example, minimum(a), witness(a))
