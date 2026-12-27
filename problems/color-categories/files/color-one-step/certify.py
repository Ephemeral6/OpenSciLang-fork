"""Reconstruct the meaning of each price directly, using Python integer arithmetic.
Do not publish the internal respondent-level coefficients.
"""
import argparse
from collections import Counter
from itertools import combinations
import csv
from pathlib import Path
import sys

from localstudy import EDGES, load
from limits import SCALE


def neighborhood(n=320):
    assert n == 320
    return [sorted({i, (i//40)*40+(i-1) % 40, (i//40)*40+(i+1) % 40}
                   | ({i-40} if i>=40 else set()) | ({i+40} if i<280 else set()))
            for i in range(320)]


def certify(x, mode, cert, use_star=False, edges=EDGES, near=None):
    """No constraint matrix or solver residuals are taken on trust."""
    n = len(x[0])
    if near is None:
        near = neighborhood(n)
    strict = mode == "M1B"
    assert strict or mode == "S1B"
    assert not use_star or strict
    expected, y, z, q = cert
    demand = [Counter(col) for col in zip(*x)]
    amounts = iter(map(int, y))
    limits = list(map(int, z))
    assert all(t >= 0 for t in limits)
    it = iter(limits)
    site = list(map(int, q))
    base = sum(site)
    personal = []
    for row in x:
        keys = range(n) if strict else dict.fromkeys(row)
        p = {k: next(amounts) for k in keys}
        base += sum(p.values()) if strict else sum(p[t] for t in row)
        personal.append(p)
    chip = []
    for col in demand:
        chip.append({word: next(amounts) for word in sorted(col)})
        base += sum(chip[-1][word]*count for word, count in col.items())
    assert next(amounts, None) is None and len(site) == len(x)*n
    assert expected == base
    # For each site and permissible original answer, allocate its total budget.
    # Duplicate occurrences are distinct for M and coincide for S.
    credit = {}
    support = []
    for r, row in enumerate(x):
        for i in range(n):
            d = {}
            for j in near[i]:
                word = row[j]
                if word not in demand[i]:
                    continue
                origin = j if strict else word
                d.setdefault(word, set()).add(origin)
                credit[r, i, origin] = site[n*r+i]+personal[r][origin]+chip[i][word]
            support.append(d)
    covered = []
    groups = {}
    for r, row in enumerate(x):
        for i, j in edges:
            left, right = support[n*r+i], support[n*r+j]
            for word in sorted(set(left).intersection(right)):
                a, b = left[word], right[word]
                if strict and len(a | b) == 1:
                    continue
                first, second = next(it), next(it)
                score = first + second
                for key in a:
                    credit[r, i, key] -= first
                for key in b:
                    credit[r, j, key] -= second
                if strict:
                    for skip in sorted(a & b):
                        w = next(it)
                        score += w
                        for v, origins in [(i, a), (j, b)]:
                            for t in origins-{skip}:
                                credit[r, v, t] -= w
                if use_star:
                    groups.setdefault((r, i, word), []).append((len(covered), b))
                    groups.setdefault((r, j, word), []).append((len(covered), a))
                covered.append(score)
    for (r, i, word), neighbors in groups.items():
        mid = support[r*n+i][word]
        for k in range(2, len(neighbors)+1):
            for group in combinations(neighbors, k):
                tokens = set().union(*(pool for uid, pool in group))
                caps = {a: min(k, len(tokens-{a})) for a in mid}
                if min(caps.values()) == k:
                    continue
                rate = next(it)
                for uid, _ in group:
                    covered[uid] += rate
                for a, cap in caps.items():
                    credit[r, i, a] -= cap*rate
    assert next(it, None) is None
    assert all(v >= SCALE for v in covered)
    assert all(v >= 0 for v in credit.values())
    return len(x)*len(edges)-base//SCALE, (len(credit), len(covered), len(limits))


def main(args):
    from dual import search
    from stars import strengthen
    with args.bounds.open(encoding="utf-8") as f:
        table = {(int(v["language"]), v["rule"]): v for v in csv.DictReader(f)}
    total = Counter()
    for i, _, x in load(args.archive, args.ids or range(1, 111)):
        for mode in ("S1B", "M1B"):
            row = table[i, mode]
            stars = row["method"] == "star"
            if stars:
                cert, trace, size = strengthen(x, mode, epochs=7, steps=400)
            else:
                cert, trace, size = search(x, mode, epochs=7, steps=180)
            low, stats = certify(x, mode, cert, stars)
            assert size == stats and low == int(row["lower"])
            assert stats == tuple(int(row[k]) for k in ("decisions", "agreements", "inequalities"))
            total.update(rows=1, decisions=size[0], agreements=size[1], inequalities=size[2])
        print(i, total["rows"], flush=True)
    print(total)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("bounds", type=Path)
    p.add_argument("--ids", type=int, nargs="+")
    main(p.parse_args())
