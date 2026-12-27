"""Constructions with exact per-person and per-chip term totals. Python >=3.9."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT/"color-grid-coupling"))
from grid import EDGES, POSITIONS, parse_archive, tv

PRIOR = ROOT/"color-grid-coupling"/"bounds.csv"


def load(archive, selected, relaxed=False):
    for i, name, _, n in parse_archive(archive, selected, relaxed):
        people = set.intersection(*(set(n[v]) for v in POSITIONS))
        if len(people) < 10:
            continue
        words = sorted({n[v][s] for v in POSITIONS for s in people})
        labels = {t: j for j, t in enumerate(words)}
        # Canonical order by answers, independent of the archive's speaker numbers.
        x = sorted(tuple(labels[n[v][s]] for v in POSITIONS) for s in people)
        yield i, name, x


def cost(x):
    return sum(row[i] != row[j] for row in x for i, j in EDGES)


def valid(x, y):
    return (len(x) == len(y) and all(len(r) == 320 for r in y)
            and list(map(Counter, x)) == list(map(Counter, y))
            and list(map(Counter, zip(*x))) == list(map(Counter, zip(*y))))


def solve(exe, x, seed, steps, mode):
    payload = [len(x), max(map(max, x))+1, *(t for row in x for t in row)]
    res = subprocess.run([str(exe), str(seed), str(steps), str(mode)], text=True,
                         input=" ".join(map(str, payload)), capture_output=True, check=True)
    y = [tuple(map(int, v.split())) for v in res.stdout.splitlines()]
    trace = list(map(int, res.stderr.split()))
    assert valid(x, y)
    assert len(trace) == steps+1 and trace == sorted(trace, reverse=True)
    assert trace[0] == cost(x) and trace[-1] == cost(y)
    return trace


def main(a):
    with PRIOR.open(encoding="utf-8") as f:
        prev = {int(r["language"]): r for r in csv.DictReader(f)}
    modes = [(3, a.offset+t) for t in range(a.starts)]
    if a.compare:
        modes += [(1, 0), (2, 0)]
    with a.out.open("x", encoding="utf-8", newline="") as f, ThreadPoolExecutor(a.jobs) as pool:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["language", "name", "m", "base", "observed", "mode", "seed", "rounds",
                    "after1", "after5", "after10", "final"])
        sums = Counter()
        for i, name, x in load(a.archive, a.ids or range(1, 111), a.relaxed):
            h = list(map(Counter, zip(*x)))
            b = sum(tv(h[u], h[v]) for u, v in EDGES)
            o = cost(x)
            if not a.relaxed:
                assert [len(x), b, o] == [int(prev[i][k]) for k in ("m", "base", "observed")]
            jobs = [(mode, 100*i+j, pool.submit(solve, a.binary.resolve(), x, 100*i+j, a.rounds, mode))
                    for mode, j in modes]
            values = []
            for mode, seed, job in jobs:
                path = job.result()
                assert b <= path[-1] <= o
                if not a.relaxed:
                    assert path[-1] >= int(prev[i]["lower"])
                w.writerow([i, name, len(x), b, o, mode, seed, a.rounds,
                            path[1], path[5], path[10], path[-1]])
                values.append(path[-1])
            f.flush()
            u = min(values[:a.starts])
            print(i, o-b, o-u, values, flush=True)
            sums.update(languages=1, people=len(x), base=b, observed=o, feasible=u)
        print(sums)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ["archive", "binary", "out"]:
        p.add_argument(k, type=Path)
    p.add_argument("--starts", type=int, default=3)
    p.add_argument("--offset", type=int, default=0)
    p.add_argument("--rounds", type=int, default=30)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--compare", action="store_true")
    p.add_argument("--relaxed", action="store_true")
    p.add_argument("--ids", type=int, nargs="+")
    main(p.parse_args())
