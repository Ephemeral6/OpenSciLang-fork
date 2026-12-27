"""Small exact controls, including a failure of local support to imply a matching."""
from collections import Counter
from itertools import permutations, product
from random import Random
import sys
from pathlib import Path

from localstudy import perfect, run_case, geometry, counts
from dual import search
from stars import strengthen
from certify import certify


def audit_tiny(chart, cyclic):
    n = len(chart[0])
    edges = [(i, i+1) for i in range(n-1)]+([(n-1, 0)] if cyclic else [])
    near = [sorted({i} | {b for a, b in edges if a == i} | {a for a, b in edges if b == i})
            for i in range(n)]
    def cost(rows):
        return sum(row[u] != row[v] for row in rows for u, v in edges)
    choices = []
    for row in chart:
        perms = {}
        for perm in permutations(range(n)):
            word = tuple(row[i] for i in perm)
            if all(any(row[j] == word[i] for j in near[i]) for i in range(n)):
                perms[word] = perms.get(word, False) or all(a in near[i] for i, a in enumerate(perm))
        for word, allowed in perms.items():
            assert allowed == perfect(row, word, near)
        choices.append(perms)
    hist = list(map(Counter, zip(*chart)))
    weak = strong = cost(chart)
    for y in product(*(list(c) for c in choices)):
        if list(map(Counter, zip(*y))) != hist:
            continue
        weak = min(weak, cost(y))
        if all(p[row] for p, row in zip(choices, y)):
            strong = min(strong, cost(y))
    assert weak <= strong
    for rule, solver in [("S1B", search), ("M1B", search), ("M1B", strengthen)]:
        cert, _, dims = solver(chart, rule, epochs=2, steps=40, edges=edges, shape=near)
        bound, size = certify(chart, rule, cert, solver == strengthen, edges=edges, near=near)
        assert size == dims and bound <= (strong if rule=="M1B" else weak)
    return weak, strong


def main():
    assert sum((Counter("BG")-Counter("GB")).values()) == 0
    assert [sum(a != b for a, b in zip("BG", v)) for v in ("BG", "GB")] == [0, 2]
    line = [[j for j in range(6) if abs(i-j)<=1] for i in range(6)]
    x, y = "AABABB", "ABBAAB"
    for before, after in ((x,y), (y,x)):
        assert Counter(before)==Counter(after)
        assert all(any(before[j]==after[i] for j in line[i]) for i in range(6))
        assert not perfect(before, after, line)
    rng = Random(1771)
    total = different = 0
    for shape in (False, True):
        cases = [(seq[:4], seq[4:]) for seq in product(range(2), repeat=8)]
        cases.extend(tuple(tuple(rng.randrange(3) for _ in range(4)) for _ in range(3))
                     for _ in range(80))
        for v in cases:
            a, b = audit_tiny(v, shape)
            different += a != b
            total += 1
    print("tiny optima", total, "different", different, "certificate tests", total*3)
    if len(sys.argv) == 2:
        exe = Path(sys.argv[1]).resolve()
        a = tuple((i//40+i%40) % 2 for i in range(320))
        chart = [a, tuple(1-v for v in a)]
        assert counts(chart)==(0,1200)
        for rule in ("S0B", "M0B"):
            trace, changed, missed, _ = run_case(exe,chart,rule,0,10)
            assert (trace[-1],changed,missed)==(1200,0,0)
        assert 39 in geometry(1,"H")[0] and 40 not in geometry(1,"H")[0]
        assert 40 in geometry(1,"V")[0] and 39 not in geometry(1,"V")[0]
        print("zero-radius and wraparound controls passed")


if __name__ == "__main__":
    main()
