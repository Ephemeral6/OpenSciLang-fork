"""Independent rank calculation and feasibility checks. Pass the XLSX and output directory."""
import csv
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path
import random
import sys

from source import LETTERS, read


def rebuilt(rows, blocks=("EFG", "H", LETTERS[8:])):
    # Count strictly lower and strictly higher observations directly, no sorting.
    ranks = {x["A"]: {c: sum((y[c] < x[c])-(y[c] > x[c]) for y in rows)
                       for c in LETTERS[4:]} for x in rows}
    return {i: {j: tuple(sum(abs(ranks[i][c]-ranks[j][c]) for c in block)
                           * (18//len(block)) for block in blocks)
                for j in ranks if i != j} for i in ranks}


def value(w, d):
    return w[0]*d[0]+w[1]*d[1]+w[2]*d[2]


def nearest(tab, w):
    m = min(value(w, d) for d in tab.values())
    return {j for j, d in tab.items() if value(w, d) == m}


def diff(tab, j, k):
    return tuple(a-b for a, b in zip(tab[j], tab[k]))


def vertices(tab, j):
    # Enumerate all pairs of boundary lines. Consistent sign fixes orientation.
    lines = [diff(tab, j, k) for k in tab if k != j]
    lines += [(-1, 0, 0), (0, -1, 0), (0, 0, -1)]
    result = set()
    for (a, b, c), (x, y, z) in combinations(lines, 2):
        u = (b*z-c*y, c*x-a*z, a*y-b*x)
        s = sum(u)
        if not s:
            continue
        if s < 0:
            u = tuple(-t for t in u)
        if min(u) >= 0 and all(value(u, v) <= 0 for v in lines):
            result.add(tuple(F(t, abs(s)) for t in u))
    return result


def parse_vertices(s):
    for v in s.split():
        w = list(map(int, v.split("/")))
        yield tuple(F(x, sum(w)) for x in w)


def verify(path, out):
    all_rows = read(path)
    rows = [x for x in all_rows if x["B"] != "Unknown"]
    groups = {r["A"]: r["B"] for r in rows}
    a, b, c = group = ("KW 2329", "KW 2332", "KW 2365")
    table = rebuilt(rows)
    alternative = rebuilt(rows, ("EG", "H", LETTERS[8:]))

    def records(name):
        with (Path(out)/name).open(encoding="utf-8", newline="") as stream:
            return list(csv.DictReader(stream))

    for r in records("neighbors.csv"):
        i = r["Museum #"]
        for k, w in zip(("equal", "noPbRatios", "noSn", "noElements"),
                        ((1, 1, 1), (0, 1, 1), (1, 0, 1), (1, 1, 0))):
            assert set(r[k+"_ids"].split("|")) == nearest(table[i], w)
    for row in records("p2b.csv"):
        i, j = row["Museum #"], row["partner"]
        assert vertices(table[i], j) == set(parse_vertices(row["vertices_Pb_Sn_elements"]))
    # Three supporting lines alone give the whole closed polygon in the claim.
    subset = {j: table[a][j] for j in (c, "KW 0412", "KW 0518b", "Lot 9267")}
    assert vertices(subset, c) == vertices(table[a], c)
    claim = json.loads(Path(__file__).with_name("claim.json").read_text(encoding="utf-8"))
    for case in claim["cases"]:
        w = tuple(F(case["inputs"][k]) for k in ("p", "s", "e"))
        if case["kind"] == "invalid":
            assert min(w) < 0 or sum(w) == 0
        else:
            assert (c in nearest(table[a], w)) == case["expected"]
    for i, j, w, j_alt in zip(group, (c, c, b), ((1, 4, 12), (1, 1, 3), (1, 1, 1)), (b, a, a)):
        assert nearest(table[i], w) == {j}
        assert nearest(alternative[i], (1, 5, 1)) == {j_alt}

    cert = [(a, b, "KW 0412", "KW 0643", 2, 1, (360, 36, 686)),
            (c, a, "KW 0133", b, 2, 3, (708, 36, 98)),
            (a, c, "KW 0412", "Lot 9267", F(751, 24), F(67, 8), (4570, 1713, -1144)),
            (c, b, "KW 0400", "KW 2887", F(653, 12), F(568, 3), (-225187, -75624, 73939))]
    for i, j, k, t, m, n, target in cert:
        u, v = diff(table[i], j, k), diff(table[i], j, t)
        assert tuple(m*x+n*y for x, y in zip(u, v)) == target
        print(i, j, k, u, t, v, "=>", target)
    assert F(1713, 2857)-F(75624, 149563) == F(40143651, 427301491) > 0

    # Two cuts of a unit interval sample barycentric weights uniformly in area.
    # This sanity check does not serve as an infeasibility proof.
    for seed in (17, 2022, 876966):
        rng = random.Random(seed)
        count = [0, 0, 0]
        for _ in range(10000):
            x, y = sorted((rng.random(), rng.random()))
            w = (x, y-x, 1-y)
            wins = [groups[min(table[i], key=lambda j: value(w, table[i][j]))] == "P2B"
                    for i in group]
            assert not all(wins)
            count = [x+y for x, y in zip(count, wins)]
        print("Seed and same-group counts per 10000", seed, *count)


if __name__ == "__main__":
    verify(*sys.argv[1:])
