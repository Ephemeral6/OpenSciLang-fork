"""Check the complete-pool certificates via clipped conditional probabilities.
Uses only hist1..4 and prefix, without importing the aggregation program.
"""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import csv
import sys


def rows(path, name):
    with (path/(name+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def majority(p, count):
    # Probability distribution by repeated Bernoulli convolution.
    a = [Q(1)]
    for j in range(count):
        b = [Q(0)]*(len(a)+1)
        for k, x in enumerate(a):
            b[k] += (1-p)*x
            b[k+1] += p*x
        a = b
    assert sum(a) == 1
    return sum(a[count//2+1:])


def profile(h1, h2):
    jumps = defaultdict(Q)
    for sign, h in ((1, h1), (-1, h2)):
        for p, mass in h.items():
            gap = 2*p-1
            if gap:
                jumps[abs(gap)] += sign*(1 if gap > 0 else -1)*mass
    # At each margin threshold, clip every probability symmetrically
    # before computing the difference in the two five-vote probabilities.
    psi = {x: majority((1+x)/2, 5)-Q(1, 2) for x in jumps}
    for x in sorted(jumps):
        area = sum(mass*psi[min(v, x)] for v, mass in jumps.items())
        yield x, area, area/(2*psi[x])


def controls():
    # Both invented examples use possible assignment grid points.
    b = {Q(129, 252): Q(1)}
    a = {Q(103, 210): Q(3, 4), Q(1): Q(1, 4)}
    contrast = list(profile(a, b))
    assert contrast[-1][1] > 0 and min(t[2] for t in contrast) < 0
    # A has higher five-vote probability, yet a lower limiting probability.
    assert sum(v for p, v in a.items() if p > Q(1, 2)) == Q(1, 4)
    assert sum(v for p, v in b.items() if p > Q(1, 2)) == 1
    # Two deterministic rates above half both tend to a full vote.
    # A strict finite advantage need not admit a uniform positive bound.
    assert min(t[2] for t in profile({Q(1): Q(1)}, b)) == 0
    assert min(t[2] for t in profile({Q(1): Q(1)}, {Q(1, 3): Q(1)})) > 0
    assert all(t[1] == 0 for t in profile(b, b))
    print("reversal control", contrast[-1][1], "minimum", min(t[2] for t in contrast))


def verify(folder, summary):
    controls()
    cert = rows(summary, "prefix")
    keys = {}
    for row in cert:
        x = Q(int(row["x"]), int(row["D"]))
        tag = (int(row["origin"]), int(row["other"]), x)
        assert tag not in keys
        keys[tag] = Q(int(row["integral_numerator"]), 16*int(row["D"])**5*int(row["norm"]))
    for origin in range(1, 5):
        h = defaultdict(lambda: defaultdict(Q))
        flags = defaultdict(Q)
        seen = set()
        for r in rows(folder, "hist"+str(origin)):
            m, i = int(r["m"]), int(r["id"])
            assert (i, m) not in seen
            seen.add((i, m))
            assert int(r["origin"]) == origin
            g, d = comb(int(r["n"]), 10), comb(10, m)
            counts = list(map(int, r["distribution"].split()))
            assert len(counts) == d+1 and sum(counts) == g and min(counts) >= 0
            for success, count in enumerate(counts):
                h[m][Q(success, d)] += Q(count, 79*g)
            flags[m] += Q(int(r["near_edge"])+int(r["near_ring"]), 79*g)
        assert len(seen) == 553 and all(sum(a.values()) == 1 for a in h.values())
        assert set(h) == set(range(2, 9))
        for count, best in [(1, 5), (3, 6 if origin == 4 else 5)]:
            scores = {m: sum(majority(p, count)*w for p, w in a.items()) for m, a in h.items()}
            assert all(scores[best]-scores[m] > flags[best]+flags[m] for m in scores if m != best)
        worst = Q(1)
        for m in h:
            if m == 6:
                continue
            for x, area, ratio in profile(h[6], h[m]):
                assert keys.pop((origin, m, x)) == area
                worst = min(worst, ratio-flags[6]-flags[m])
        assert worst > 0
        print(origin, worst, float(worst))
    assert len(keys) == 0
    print("prefix checks", len(cert))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    verify(Path(sys.argv[1]), Path(sys.argv[2]))
