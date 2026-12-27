"""Lower bound from requiring the observed per-person vocabularies."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import sys

from quota import EDGES, PRIOR, load


def direct(a, b, support):
    # Arc capacity 1 per participant, enforcing disjoint direct transfers.
    left, right = a-b, b-a
    demand = sum(left.values())
    if not demand:
        return 0
    cut = defaultdict(Counter)
    source, sink = -1, -2
    for t, qty in left.items():
        cut[source][("L", t)] = qty
    for t, qty in right.items():
        cut[("R", t)][sink] = qty
    for j, words in enumerate(support):
        l, r = words & left.keys(), words & right.keys()
        if l and r:
            for t in l:
                cut[("L", t)][j] = 1
            cut[j][("M", j)] = 1
            for t in r:
                cut[("M", j)][("R", t)] = 1
    flow = 0
    while flow < demand:
        seen = {source: source}
        q = [source]
        for u in q:
            for v, qty in cut[u].items():
                if qty > 0 and v not in seen:
                    q.append(v)
                    seen[v] = u
            if sink in seen:
                break
        if sink not in seen:
            break
        v = sink
        while v != source:
            u = seen[v]
            cut[u][v] -= 1
            cut[v][u] += 1
            v = u
        flow += 1
    return demand-flow


def losses(rows):
    totals = [Counter(r) for r in rows]
    supports = [set(c) for c in totals]
    repeat = Counter(t for c in totals for t, n in c.items() if n >= 2)
    h = list(map(Counter, zip(*rows)))
    extra = []
    for u, v in EDGES:
        a, b = h[u], h[v]
        missing = sum(((a & b)-repeat).values())
        extra.append(max(missing, direct(a, b, supports)))
    return sum(extra), sum(q > 0 for q in extra)


def main(archive, out):
    with PRIOR.open(encoding="utf-8") as f:
        prior = {int(r["language"]): r for r in csv.DictReader(f)}
    sums = Counter()
    with out.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["language", "affected_edges", "forced_extra", "prior_extra", "combined_lower"])
        for i, name, x in load(archive, range(1, 111)):
            add, edges = losses(x)
            b, low = int(prior[i]["base"]), int(prior[i]["lower"])
            w.writerow([i, edges, add, low-b, max(low, b+add)])
            sums.update(extra=add, edges=edges, improved=int(b+add > low),
                        combined=max(low, b+add))
    print(sums)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
