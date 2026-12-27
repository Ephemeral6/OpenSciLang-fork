"""Which numbers of same-speaker label changes are compatible with two histograms?

Python 3.9+, standard library. The histograms use the same label order. Only
their counts and the number m of common respondents are known. Zero entries
are allowed. A witness is an m-element list of pairs of label indices.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement


def endpoints(a, b, m):
    if (len(a) != len(b) or not isinstance(m, int)
            or any(not isinstance(x, int) or x < 0 for v in (a, b) for x in v)
            or not 0 <= m <= min(sum(a), sum(b))):
        raise ValueError("invalid counts or overlap")
    common = sum(map(min, a, b))
    peak = max((x+y for x, y in zip(a, b)), default=0)
    return max(0, m-common), min(m, sum(a)+sum(b)-peak)


def possible(a, b, m):
    """Exact set, including the two exceptional cases under complete pairing."""
    low, high = endpoints(a, b, m)
    full = sum(a) == sum(b) == m
    labels = sum(x+y > 0 for x, y in zip(a, b))
    if full and labels == 2:
        return set(range(low, high+1, 2))
    values = set(range(low, high+1))
    if full and low == 0:
        values.discard(1)
    return values


def witness(a, b, m, r):
    """Construct a pairing by reserving exactly m-r agreements. Return None
    when it cannot be done. Does not use the classification in possible().
    """
    endpoints(a, b, m)  # validate inputs
    if not isinstance(r, int) or not 0 <= r <= m:
        return None
    f = sum(a) + sum(b) - 2*m
    diag = [max(0, (x+y-f-r+1)//2) for x, y in zip(a, b)]
    caps = list(map(min, a, b))
    need = m - r - sum(diag)
    if need < 0 or any(z > c for z, c in zip(diag, caps)):
        return None
    for i, cap in enumerate(caps):
        add = min(need, cap-diag[i])
        diag[i] += add
        need -= add
    if need:
        return None

    left = [i for i, x in enumerate(a) for _ in range(x-diag[i])]
    right = [i for i, y in enumerate(b) for _ in range(y-diag[i])]
    diff = []
    while len(diff) < r:
        # Pair any two free observations of different labels.
        pair = next(((x, y) for x in left for y in right if x != y), None)
        if pair is not None:
            x, y = pair
            left.remove(x)
            right.remove(y)
            diff.append(pair)
        else:
            # The free labels coincide. Split a pair avoiding that label.
            t = left.pop()
            assert right[-1] == t
            right.pop()
            j = next(j for j, pair in enumerate(diff) if t not in pair)
            x, y = diff.pop(j)
            diff.extend([(x, t), (t, y)])
    return diff + [(i, i) for i, z in enumerate(diag) for _ in range(z)]


@lru_cache(None)
def enumerate_counts(a, b, m):
    """Independent exhaustive recursion: skip or match the next left item.
    No diagonal restrictions or formula-based pruning are used.
    """
    if not m:
        return frozenset([0])
    i = next(i for i, x in enumerate(a) if x)
    rest = a[:i] + (a[i]-1,) + a[i+1:]
    out = set()
    if sum(rest) >= m:
        out.update(enumerate_counts(rest, b, m))
    for j, y in enumerate(b):
        if y:
            remaining = b[:j] + (y-1,) + b[j+1:]
            out.update(r + (i != j) for r in enumerate_counts(rest, remaining, m-1))
    return frozenset(out)


def audit(k, limit):
    hist = [tuple(seq.count(i) for i in range(k)) for n in range(limit+1)
            for seq in combinations_with_replacement(range(k), n)]
    cases = holes = feasible = impossible = 0
    for a in hist:
        for b in hist:
            for m in range(min(sum(a), sum(b))+1):
                cases += 1
                values = enumerate_counts(a, b, m)
                assert endpoints(a, b, m) == (min(values), max(values))
                assert possible(a, b, m) == values, (a, b, m, values)
                holes += len(values) < max(values) - min(values) + 1
                for r in range(m+1):
                    pairs = witness(a, b, m, r)
                    if r not in values:
                        impossible += 1
                        assert pairs is None
                        continue
                    feasible += 1
                    assert len(pairs) == m and sum(x != y for x, y in pairs) == r
                    for j, v in enumerate((a, b)):
                        used = Counter(pair[j] for pair in pairs)
                        assert all(0 <= i < k and n <= v[i] for i, n in used.items())
    print(k, limit, cases, holes, feasible, impossible)
    enumerate_counts.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so the tests are active.")
    for right, expected in [("BG", 0), ("GB", 2)]:
        left = "BG"
        a, b = (tuple(s.count(t) for t in "BG") for s in (left, right))
        assert sum(x != y for x, y in zip(left, right)) == expected
        assert possible(a, b, 2) == enumerate_counts(a, b, 2) == {0, 2}
        print(left, right, expected, sorted(possible(a, b, 2)))
    assert possible((2, 2, 1), (2, 2, 1), 5) == {0, 2, 3, 4, 5}
    assert possible((1, 1), (1, 2), 2) == {0, 1, 2}
    assert possible((3, 0), (0, 2), 2) == {2}
    print("labels limit cases cases_with_holes feasible_r impossible_r")
    for k, limit in [(2, 10), (3, 7), (4, 5), (5, 4)]:
        audit(k, limit)
