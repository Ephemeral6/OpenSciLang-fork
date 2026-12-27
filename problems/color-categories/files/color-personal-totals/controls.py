"""Independent exhaustive block and local-bound controls."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
from random import Random
import subprocess
import sys

from quota import cost, valid
from support import direct


def best(k, arcs):
    ans = 0
    for bits in product((False, True), repeat=len(arcs)):
        score = 0
        net = [0]*k
        for choose, (u, v, d) in zip(bits, arcs):
            if choose:
                net[u] -= 1
                net[v] += 1
                score += d
        if not any(net):
            ans = min(ans, score)
    return ans


def check(exe):
    assert (Counter("BG")-Counter("GB")).total() == 0
    assert sum(a != b for a, b in zip("BG", "BG")) == 0
    assert sum(a != b for a, b in zip("BG", "GB")) == 2
    tests = [(3, [(0, 1, -3), (1, 2, -1), (2, 0, 1)]),
             (3, [(0, 1, -3), (1, 2, -1)])]
    for d in product((-1, 0, 1), repeat=6):
        tests.append((3, [(u, v, w) for (u, v), w in zip(permutations(range(3), 2), d)]))
    rng = Random(691)
    for _ in range(300):
        k = rng.randrange(2, 6)
        tests.append((k, [(*rng.sample(range(k), 2), rng.randrange(-8, 9))
                          for j in range(rng.randrange(3, 12))]))
    payload = []
    for k, edges in tests:
        payload.extend([k, len(edges), *(x for edge in edges for x in edge)])
    out = subprocess.run([str(exe), "test"], input=" ".join(map(str, payload)),
                         text=True, capture_output=True, check=True)
    got = list(map(int, out.stdout.split()))
    assert got == [best(k, edges) for k, edges in tests]
    assert got[:2] == [-3, 0]
    # Two people, three terms per chip allowed. Enumerate all observed row
    # pairs on three chips. Their cost on edge (0,1) must dominate the bound.
    count = 0
    for v in product(range(3), repeat=6):
        rows = [v[:3], v[3:]]
        a, b = (Counter(r[i] for r in rows) for i in (0, 1))
        sup = [set(r) for r in rows]
        z = direct(a, b, sup)
        rep = Counter(t for r in rows for t, n in Counter(r).items() if n >= 2)
        lower = sum((a-b).values())+max(z, sum(((a & b)-rep).values()))
        assert lower <= sum(r[0] != r[1] for r in rows)
        count += 1
    assert direct(Counter("AB"), Counter("BC"), [set("AB"), set("BC")]) == 1
    x = [tuple((i//40+i%40) % 2 for i in range(320))]
    x.append(tuple(1-v for v in x[0]))
    y = [tuple(int(i % 40 < 20) for i in range(320))]
    y.append(tuple(1-v for v in y[0]))
    assert valid(x, y) and cost(x) == 1200 and cost(y) == 32
    assert not valid(x, [[0]*320, [1]*320])
    assert not valid(x, [y[0], y[0]])
    print("circulations", len(tests), "local bounds", count, "chart controls passed")


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
