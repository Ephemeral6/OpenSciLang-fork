"""Recheck published arithmetic, lower certificates and regenerated synthetic witnesses.
Run with standard Python, assertions enabled. A compiled swaps.cpp is needed only
to recheck the constructive upper bounds. No optimization package is needed.
"""
import argparse
from collections import Counter, defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean, median
from subprocess import run
from zipfile import ZipFile

from lower import check, parse


def independent(archive):
    assert sha256(archive.read_bytes()).hexdigest() == (
        "6708e7edf8ee7fa65977b545bc8cb28b0918e8ab235d21527f140e4d95aae19a")
    with ZipFile(archive) as z:
        def source(name):
            b = z.read("WCS-Data-20110316/"+name+".txt")
            return csv.reader(b.decode("utf-8").splitlines(), delimiter="\t", quoting=csv.QUOTE_NONE)
        terms = defaultdict(set)
        it = source("dict")
        next(it)
        for lang, _, word, code in it:
            terms[lang, code].add(word)
        dictionary = {key: len(v) for key, v in terms.items()
                      if key[1] not in ("??", "") and not v & {"blank", "??", "unknown", "unclear"}}
        grid = {chip: (ord(pos[0])-66)*40+int(pos[1:])-1
                for chip, row, col, pos in source("chip") if col != "0"}
        assert sorted(grid.values()) == list(range(320))
        data = defaultdict(lambda: defaultdict(dict))
        stats = Counter()
        for lang, who, chip, code in source("term"):
            stats["raw"] += 1
            if chip not in grid:
                stats["gray"] += 1
                continue
            row = data[int(lang)][who]
            assert grid[chip] not in row
            row[grid[chip]] = (code, dictionary.get((lang, code), 0))
    print(stats)
    for i in sorted(data):
        rows = list(data.pop(i).values())
        assert all(len(r) == 320 for r in rows)
        for relaxed in (False, True):
            keep = {1} if not relaxed else set(dictionary.values())
            valid = sum(v in keep for r in rows for _, v in r.values())
            answers = [[r[t][0] for t in range(320)] for r in rows
                       if all(v in keep for _, v in r.values())]
            yield i, relaxed, len(rows), valid, answers


def graph():
    edges = []
    for i in range(320):
        edges.append((i, i-39 if i % 40 == 39 else i+1))
    return edges+[(i, i+40) for i in range(280)]


def flow(h):
    # Independent optimum packing via bipartite weighted vertex cover.
    weights = {}
    for v in range(280):
        j = v+1 if v % 40 < 39 else v-39
        ring = (v, j, j+40, v+40)
        m = sum(h[v].values())
        terms = set().union(*(h[i] for i in ring))
        p = [tuple(h[i][t] for i in ring) for t in terms]
        base = 4*m-sum(min(x[u], x[u-1]) for u in range(4) for x in p)
        bounds = [base, 2*m-2*sum(map(min, p))]
        for k in range(4):
            z = 0
            for x in p:
                a, b, c, d = x[k:]+x[:k]
                z += min(a, b, d)+min(b+d, c+min(x))
            bounds.append(3*m-z)
        weights[v] = max(bounds)-base
    cap = defaultdict(Counter)
    total = sum(weights.values())
    for v, w in weights.items():
        if not w:
            continue
        r, c = divmod(v, 40)
        if (r+c) % 2:
            cap[v][-2] = w
        else:
            cap[-1][v] = w
            for u in (v-40, v+40, 40*r+(c+1) % 40, 40*r+(c-1) % 40):
                if weights.get(u, 0):
                    cap[v][u] = total+1
    cover = 0
    while True:
        prev = {-1: None}
        queue = deque([-1])
        while queue and -2 not in prev:
            v = queue.popleft()
            for u, remaining in cap[v].items():
                if u not in prev and remaining:
                    prev[u] = v
                    queue.append(u)
        if -2 not in prev:
            break
        u = -2
        while u != -1:
            v = prev[u]
            cap[v][u] -= 1
            cap[u][v] += 1
            u = v
        cover += 1
    return weights, total-cover


def verify_chart(exe, h, row, edges):
    v = {x: n for n, x in enumerate(sorted(set().union(*h)))}
    m = int(row["m"])
    raw = [320, m, 600]+[x for edge in edges for x in edge]
    cols = [Counter({v[k]: value for k, value in hist.items()}) for hist in h]
    for c in cols:
        raw.extend(sorted(c.elements()))
    answer = run([str(exe), row["seed"], row.get("sweeps", "96"), "32"],
                 input="\n".join(map(str, raw)), text=True, capture_output=True, check=True)
    numbers = answer.stdout.split()
    assert len(numbers) == 1+320*m
    chart = list(map(int, numbers[1:]))
    assert sha256(" ".join(numbers[1:]).encode("ascii")).hexdigest() == row["sha256"]
    for i, col in enumerate(cols):
        assert Counter(chart[m*i:m*(i+1)]) == col
    count = sum(chart[m*i+r] != chart[m*j+r] for r in range(m) for i, j in edges)
    assert count == int(row["upper"]) == int(numbers[0])
    return count


def report(summary):
    m, b, o, l, u = map(sum, zip(*summary))
    print("N people base observed lower upper", len(summary), m, b, o, l, u)
    for title, r in (("lower", 3), ("upper", 4)):
        q = [F(x[r]-x[1], x[2]-x[1]) for x in summary]
        print(title, "pooled mean median min max",
              (sum(x[r] for x in summary)-b)/(o-b), *map(float, (mean(q), median(q), min(q), max(q))))
    print("unresolved spread", Counter(x[4]-x[3] for x in summary))


def audit(a):
    def read(name):
        with (a.directory/name).open(encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f))
    records = [{int(r["language"]): r for r in read(name)} for name in ("bounds.csv", "relaxed.csv")]
    cohort = {int(r["language"]): r for r in read("cohorts.csv")}
    trials = defaultdict(list)
    for r in read("trials.csv"):
        trials[int(r["language"])].append((int(r["upper"]), r["seed"], r["sweeps"]))
    prices = {i: (s, y) for i, s, y in parse((a.directory/"prices.txt").read_text(encoding="ascii"))}
    extra = {v["language"]: v for v in map(json.loads, (a.directory/"paths.jsonl").read_text().splitlines())}
    assert set(prices) == set(trials) == set(records[0])
    assert set(cohort) == set(range(1, 111))
    summary = [[], []]
    edges = graph()
    totals = Counter()
    jobs = []
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        for i, relaxed, speakers, valid, rows in independent(a.archive):
            m = len(rows)
            first = cohort[i]
            tag = "relaxed_" if relaxed else ""
            assert speakers == int(first["speakers"])
            assert valid == int(first[tag+"valid"]) and m == int(first[tag+"complete"])
            totals[tag+"valid"] += valid
            totals[tag+"complete"] += m
            assert (m >= 10) == (i in records[relaxed])
            if m < 10:
                continue
            r = records[relaxed].pop(i)
            observed = sum(row[u] != row[v] for row in rows for u, v in edges)
            h = list(map(Counter, zip(*rows)))
            separate = sum(m-sum((h[u] & h[v]).values()) for u, v in edges)
            weights, pack = flow(h)
            assert [m, observed, separate, pack] == [int(r[t]) for t in ("m", "observed", "base", "packing")]
            low, upper = separate+pack, int(r["upper"])
            if not relaxed:
                assert sum(weights.values()) == int(r["square_sum"])
                chosen = list(map(int, r["faces"].split()))
                assert sum(weights[t] for t in chosen) == pack
                assert len({frozenset((u, v)) for t in chosen for j in [edges[t][1]]
                            for u, v in ((t, j), (t, t+40), (j, j+40), (t+40, j+40))}) == 4*len(chosen)
                scale, y = prices.pop(i)
                tri, states, numerator, corr = check(h, scale, y)
                assert [tri, states, scale, numerator, corr] == [int(r[x]) for x in
                        ("tri", "states", "scale", "numerator", "correction")]
                totals.update(states=states, tri=tri-separate, pack=pack)
                assert low <= tri
                low = tri
                if i in extra:
                    data = extra.pop(i)
                    low = check(h, data["scale"], data["prices"], data["paths"])[0]
                    assert low == data["lower"] and low > tri
                    totals.update(cuts=len(data["paths"]), improved=1, added_tests=states)
                assert low == int(r["lower"])
                assert (upper, r["seed"], r["sweeps"]) in trials[i] and upper == min(trials[i])[0]
            else:
                assert upper == min(int(r[f"run{k}"]) for k in range(3))
            assert separate <= low <= upper <= observed and separate < observed
            summary[relaxed].append((m, separate, observed, low, upper))
            if a.binary:
                jobs.append(pool.submit(verify_chart, a.binary.resolve(), h, r, edges))
        assert not any(records) and not prices and not extra
        for j in jobs:
            j.result()
    print("checked synthetic charts", len(jobs), totals)
    for values in summary:
        report(values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    if not __debug__:
        parser.error("Do not disable assertions")
    audit(parser.parse_args())
