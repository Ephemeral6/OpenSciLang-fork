"""Exploratory checks on coding, similar records and out-of-sample speakers.
Run with the WCS-Data-20110316.zip path. Only aggregates are printed.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import fsum
from statistics import mean
from pathlib import Path
import sys

from wcs import MIN_EDGES, controls, edges_for, fmt, parse_archive
from estimate import fit, predict, score


def near_matches(table):
    # Compare only shared, valid chromatic answers, never two missing markers.
    profiles = defaultdict(dict)
    for pos, cell in table.items():
        for person, token in cell.items():
            profiles[person][pos] = token
    close = 0
    for x, y in combinations(profiles.values(), 2):
        common = x.keys() & y.keys()
        if len(common) >= 300:
            equal = sum(x[pos] == y[pos] for pos in common)
            close += 20*equal > 19*len(common)
    return close


def cross_table(table, chips):
    def get(pos):
        return table[pos[0], int(pos[1:])]
    a, b = map(get, chips.split("-"))
    pairs = Counter((a[p], b[p]) for p in a.keys() & b.keys())
    return pairs


def held_out_loss(pairs, params):
    """Mean Brier score, each matched respondent withheld once on this edge.
    Pool identical answers only to save work. No refitting on the test data.
    """
    m = sum(pairs.values())
    n = m-1
    a, b = Counter(), Counter()
    for (x, y), count in pairs.items():
        a[x] += count
        b[y] += count
    keys = a.keys() | b.keys()
    loss = defaultdict(float)
    for (x, y), count in sorted(pairs.items()):
        a[x] -= 1
        b[y] -= 1
        D = sum(abs(a[t]-b[t]) for t in keys) / (2*n)
        I = 1 - sum(a[t]*b[t] for t in keys) / (n*n)
        U = min(1, 2 - max(a[t]+b[t] for t in keys)/n)
        for key, p in predict(D, I, U, params).items():
            loss[key] += count*(p - int(x != y))**2 / m
        a[x] += 1
        b[y] += 1
    return loss


def evaluate(label, groups, remove):
    keep = {i: edges for i, edges in groups.items() if i not in remove}
    train = {i: edges for i, edges in keep.items() if i % 2}
    test = {i: edges for i, edges in keep.items() if not i % 2}
    params = fit(train)
    losses, worst = score(test, params)
    print(label, "training/test", len(train), len(test), "test edges", sum(map(len, test.values())))
    print("MAE", {k: fmt(mean(e[k] for e in losses))
                  for k in ("D", "I", "mid", "reg_D", "reg_DI", "H")})
    print("worst H", worst)
    return params


def main(path):
    controls()
    groups, even, flags = {}, {}, {}
    # All distinct valid codes with exactly identical transcriptions in dict.txt.
    aliases = {47: ("DL", "DA"), 67: ("V", "VE"), 84: ("F", "FK")}
    pooled = {}
    examples = {13: "G6-G7", 21: "E4-E5", 62: "H37-H38", 81: "I34-I35",
                86: "C24-C25", 95: "C5-C6", 110: "I26-I27"}
    for i, name, stats, table in parse_archive(path, range(1, 111), False):
        edges = edges_for(i, table, stats)
        if len(edges) < MIN_EDGES:
            continue
        groups[i] = edges
        if not i % 2:
            even[i] = table
        count = near_matches(table)
        if count:
            flags[i] = count
        if i in examples:
            chips = examples[i]
            cells = cross_table(table, chips)
            print(i, name, chips, "paired counts", sorted(cells.items()))
        if i in aliases:
            old, new = aliases[i]
            recoded = {pos: {p: new if label == old else label for p, label in cell.items()}
                       for pos, cell in table.items()}
            pooled[i] = edges_for(i, recoded, stats.copy())

    print("Languages with similar profiles and number of pairs", flags)
    flagged_in_paper = {45, 62, 92, 93}  # Joe & Gooyabadi 2021, footnote 1
    params = evaluate("primary", groups, set())
    evaluate("literature exclusions", groups, flagged_in_paper)
    evaluate("literature + similarity exclusions", groups, flagged_in_paper | set(flags))
    evaluate("merged exact transcriptions", {**groups, **pooled}, set())

    # The same odd-ID fits as in the primary analysis. Floating point here.
    fixed = (float(params[0]), tuple(map(float, params[1])), tuple(map(float, params[2])))
    results = {}
    for i, table in even.items():
        rows = []
        for e in groups[i]:
            pairs = cross_table(table, e["chips"])
            assert sum(pairs.values()) == e["m"]
            rows.append(held_out_loss(pairs, fixed))
        results[i] = {k: fsum(r[k] for r in rows) / len(rows) for k in rows[0]}
    for k in next(iter(results.values())):
        print("Brier", k, f"{mean(r[k] for r in results.values()):.8f}",
              "H wins", sum(r["H"] < r[k] for r in results.values()), "of", len(results))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to retain checks.")
    main(Path(sys.argv[1]))
