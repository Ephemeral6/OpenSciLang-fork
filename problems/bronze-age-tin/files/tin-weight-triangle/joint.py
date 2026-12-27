"""Closed feasibility sets, including isolated ties. Geometry discovered after inspection."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

from source import FIELDS, LETTERS, read, write
from triangle import TRI, clip, planes, share

BASE = ("EFG", "H", LETTERS[8:])


def constraints(ns, j):
    d = next(d for d, js in ns.items() if j in js)
    return [tuple(a-b for a, b in zip(d, e)) for e in ns if d != e]


def feasible(lines, poly=TRI):
    for line in lines:
        poly = clip(poly, line)
        if not poly:
            break
    return poly


def triples(rows, nbs):
    # At most one identical winning plane on an open set, checked in this cohort.
    closed, active, boundary = {}, [set() for _ in rows], [set() for _ in rows]
    for i, ns in enumerate(nbs):
        for d, js in ns.items():
            poly = feasible(tuple(a-b for a, b in zip(d, e)) for e in ns if d != e)
            if not poly:
                continue
            for j in js:
                closed[i, j] = poly
            if share(poly):
                assert len(js) == 1
                active[i].update(js)
            if any(0 in v for v in poly):
                boundary[i].update(js)
    print("closed directed cells, positive area", len(closed), sum(map(len, active)))
    freq = Counter()
    for group in combinations(range(len(rows)), 3):
        freq["all"] += 1
        if not all(any(j in active[i] for j in group) for i in group):
            continue
        freq["individually"] += 1
        if any(any(j in boundary[i] for j in group) for i in group):
            continue
        freq["interior_only"] += 1
        result = test(nbs, group)
        if not result[1]:
            freq["also_no_common"] += 1
            print("No common weights, interior only", [rows[i]["A"] for i in group])
    print("All triples with fixed distances, nested counts", freq)
    print("Original members with positive area and no boundary ties", [
        r["A"] for i, r in enumerate(rows)
        if any(rows[j]["B"] == r["B"] for j in active[i])
        and not any(rows[j]["B"] == r["B"] for j in boundary[i])])


def test(nbs, group):
    # Product of the two possible same-group partners for each focal ingot.
    choices, areas, faces = [], [], []
    for i in group:
        good = []
        a = F(0)
        on_edge = False
        for j in group:
            if j == i:
                continue
            lines = constraints(nbs[i], j)
            poly = feasible(lines)
            if poly:
                good.append(lines)
                on_edge |= any(0 in v for v in poly)
                a += share(poly)
        choices.append(good)
        areas.append(a)
        faces.append(int(on_edge))
        # Distinct competitors have distinct vectors for these searches.
        assert all(len(js) == 1 for js in nbs[i].values())
    joint = F(0)
    exists, example = False, ""
    for combo in product(*choices):
        poly = feasible(u for lines in combo for u in lines)
        if poly:
            exists = True
            joint += share(poly)
            if not example:
                v = tuple(map(sum, zip(*poly)))
                example = "/".join(map(str, v))
    assert 0 <= joint <= min(areas) <= max(areas) <= 1
    return joint, exists, areas, faces, example


def stress(rows, out):
    group = tuple(i for i, x in enumerate(rows) if x["B"] == "P2B")
    assert [rows[i]["A"] for i in group] == ["KW 2329", "KW 2332", "KW 2365"]
    distances = list(planes(rows, BASE))
    closed = []
    for i in group:
        for j in group:
            if i != j:
                poly = feasible(constraints(distances[i], j))
                hh = [F(v[2]-v[0], sum(v)) for v in poly]
                closed.append([rows[i]["A"], rows[j]["A"], "P2B", int(bool(poly)),
                               min(hh, default=""), max(hh, default=""),
                               " ".join("/".join(map(str, v)) for v in poly)])
    write(out, "p2b.csv", ["Museum #", "partner", "Group", "closed_nonempty",
                            "min_h", "max_h", "vertices_Pb_Sn_elements"], closed)
    triples(rows, distances)
    output = []

    def record(name, item, sample, blocks):
        ids = tuple(i for i, r in enumerate(sample) if r["B"] == "P2B")
        # Regenerate ranks in each reduced sample.
        ns = {i: ds for i, ds in enumerate(planes(sample, blocks)) if i in ids}
        a, ok, areas, edges, witness = test(ns, ids)
        output.append([name, item, *blocks, int(ok), a, *areas, *edges, witness])

    record("base", "-", rows, BASE)
    for col in BASE[0]+BASE[2]:
        record("omit_column", FIELDS[LETTERS.index(col)], rows,
               tuple(b.replace(col, "") for b in BASE))
    for col in "EFG":
        record("single_Pb_ratio", FIELDS[LETTERS.index(col)], rows, (col, "H", BASE[2]))
    for i, row in enumerate(rows):
        if i not in group:
            record("omit_outsider", row["A"], rows[:i]+rows[i+1:], BASE)
    write(out, "stress.csv",
          ["variant", "item", "Pb", "Sn", "elements", "common_closed", "common_area",
           "area2329", "area2332", "area2365", "edge2329", "edge2332", "edge2365",
           "example_Pb_Sn_elements"], output)
    for k in ("base", "omit_column", "single_Pb_ratio", "omit_outsider"):
        sub = [x for x in output if x[0] == k]
        print(k, len(sub), "common (including ties)", [x[1] for x in sub if x[5]],
              "all have positive area", sum(all(x[7:10]) for x in sub),
              "all have positive area, no edge, no common",
              sum(all(x[7:10]) and not any(x[10:13]) and not x[5] for x in sub))


if __name__ == "__main__":
    data = [r for r in read(sys.argv[1]) if r["B"] != "Unknown"]
    stress(data, Path(sys.argv[2]))
