"""Exhaustive checks against a row-by-row recursion independent of the formula."""
from collections import Counter
from functools import lru_cache
from itertools import product, combinations_with_replacement
import sys

from four import minimum, statistics4, witness, cost


@lru_cache(None)
def next_hist(h):
    return [(x, h[:x]+(v-1,)+h[x+1:]) for x, v in enumerate(h) if v]


@lru_cache(None)
def brute(a, b, c, d):
    # Row permutations do not change the objective. Fix the first label.
    if not any(a):
        return 0
    i, ra = next_hist(a)[0]
    best = 4*sum(a)
    for (j, rb), (k, rc), (l, rd) in product(next_hist(b), next_hist(c), next_hist(d)):
        val = (i != j)+(j != k)+(k != l)+(l != i)+brute(ra, rb, rc, rd)
        best = min(best, val)
    return best


def checks():
    # First the two one-edge examples in color-speakers.
    for y, expected in [("BG", 0), ("GB", 2)]:
        assert sum(x != t for x, t in zip("BG", y)) == expected
        assert sum((Counter("BG") - Counter(y)).values()) == 0
    for columns, optimum in [(("AB", "BC", "CA", "CA"), 4),
                              (("AB", "AC", "AD", "BD"), 5),
                              (("AAB", "AAC", "BBC", "BCC"), 7),
                              (("ABC", "ABD", "ACD", "BCD"), 6),
                              (("ABCD", "ABCE", "ABDE", "ACDE"), 6),
                              (("AA", "AB", "BB", "AB"), 4),
                              (("A", "B", "C", "D"), 4),
                              (("", "", "", ""), 0)]:
        a = list(map(Counter, columns))
        assert sum(minimum(a)) == cost(witness(a)) == optimum
    try:
        minimum([Counter("a")]*3 + [Counter()])
    except ValueError:
        return
    raise AssertionError("Unequal margins should be rejected")


def sharp_example(k, m):
    """Build the extremal example for a cycle of k >= 3 columns."""
    rows = []
    block = 0
    while len(rows) < m:
        size = min(k-1, m-len(rows))
        for j in range(1, size+1):
            rows.append([(block, 0 if min(i, size) == j else j) for i in range(k)])
        block += 1
    h = list(map(Counter, zip(*rows)))
    assert not set.intersection(*(set(c) for c in h))
    base = sum(sum((h[i]-h[i-1]).values()) for i in range(k))
    total = sum(r[i] != r[i-1] for r in rows for i in range(k))
    assert total == 2*m and total-base == (k-2)*m//(k-1)
    if k == 4:
        assert sum(minimum(h)) == total
    if m == k-1:
        assert total*k == base*2*(k-1)


def run(k, n):
    hist = [tuple(s.count(i) for i in range(k)) for s in combinations_with_replacement(range(k), n)]
    decoded = {h: Counter(dict(enumerate(h))) for h in hist}
    counts = Counter()
    for h in product(hist, repeat=4):
        # Representatives under rotations and reversal suffice for the witness
        # check, but the formula and brute-force test cover all ordered tuples.
        a = tuple(decoded[t] for t in h)
        base, g, b, side, _ = statistics4(a)
        assert base+g == brute(*h), (h, base, g, b, side, brute(*h))
        counts["tuples"] += 1
        if g:
            counts["positive"] += 1
            if g > max(0, b):
                if not counts["side_needed"]:
                    print("side example", h, base, g, b, side)
                counts["side_needed"] += 1
        if h[0] == min(h) and h[1] <= h[3]:
            assert cost(witness(a)) == base+g
            counts["constructions"] += 1
    print("k, n", k, n, dict(counts), flush=True)
    return counts


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Please run without -O")
    checks()
    for k in range(3, 41):
        for m in range(1, 51):
            sharp_example(k, m)
    print("Sharp examples checked", 38*50)
    total = Counter()
    for k, nmax in [(2, 8), (3, 5), (4, 3), (5, 2)]:
        for n in range(nmax+1):
            total.update(run(k, n))
        brute.cache_clear()
        next_hist.cache_clear()
    print("All", dict(total))
