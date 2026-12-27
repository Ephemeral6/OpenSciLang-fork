"""World Color Survey local reassignment experiment. Python 3.10+, no network."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from functools import lru_cache
from pathlib import Path
from statistics import mean, median
from subprocess import run
import sys
import time

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT/"color-personal-totals"))
from quota import cost, load, valid, EDGES, tv


@lru_cache(None)
def geometry(radius, axis):
    # Separate construction by graph expansion. Include the original position.
    near = [{i} for i in range(320)]
    for _ in range(radius):
        out = [q.copy() for q in near]
        for u, v in EDGES:
            if axis == "B" or axis == ("H" if u//40 == v//40 else "V"):
                out[u].update(near[v])
                out[v].update(near[u])
        near = out
    return [sorted(s) for s in near]


def perfect(before, after, near):
    # Different direction from the optimizer: match old occurrences to new ones.
    used = {}
    def find(v, seen):
        for t in near[v]:
            if before[v] != after[t] or t in seen:
                continue
            seen.add(t)
            if t not in used or find(used[t], seen):
                used[t] = v
                return True
        return False
    return all(find(v, set()) for v in range(len(before)))


def run_case(binary, x, setup, seed, steps, inspect=True):
    mode, radius, axis = setup
    send = [len(x), 1+max(map(max, x)), *(a for row in x for a in row)]
    start = time.perf_counter()
    p = run([str(binary), str(seed), str(steps), mode, str(radius), axis],
            input=" ".join(map(str, send)), capture_output=True, text=True, check=True)
    duration = time.perf_counter()-start
    trace = list(map(int, p.stderr.split()))
    y = [tuple(map(int, row.split())) for row in p.stdout.splitlines()]
    assert len(trace) == steps+1 and sorted(trace, reverse=True) == trace
    assert valid(x, y) and (cost(x), cost(y)) == (trace[0], trace[-1])
    near = geometry(int(radius), axis)
    assert all(any(row[j] == dest[i] for j in near[i])
               for row, dest in zip(x, y) for i in range(320))
    missed = sum(not perfect(r, q, near) for r, q in zip(x, y)) if inspect else -1
    if mode == "M" and inspect:
        assert not missed
    changed = sum(t != u for a, b in zip(x, y) for t, u in zip(a, b))
    return trace, changed, missed, duration


def counts(x):
    h = list(map(Counter, zip(*x)))
    return sum(tv(h[u], h[v]) for u, v in EDGES), cost(x)


def main(a):
    with a.output.open("x", encoding="utf-8", newline="") as f, ThreadPoolExecutor(a.jobs) as pool:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["language", "name", "n", "base", "observed", "rule", "seed",
                         "rounds", "after1", "after5", "final", "changed", "unmatched_rows"])
        totals = Counter()
        for i, name, x in load(a.archive, a.ids or range(1, 111), a.relaxed):
            base, observed = counts(x)
            totals.update(base=base, observed=observed, n=len(x))
            jobs = []
            for setup in a.rules:
                for j in range(a.starts):
                    seed = 100*i+j
                    task = pool.submit(run_case, a.binary.resolve(), x, setup, seed, a.rounds)
                    jobs.append((setup, seed, task))
            best = Counter()
            for setup, seed, job in jobs:
                trace, changed, missed, _ = job.result()
                assert base <= trace[-1] <= observed
                writer.writerow([i, name, len(x), base, observed, setup, seed,
                                 a.rounds, trace[1], trace[5], trace[-1], changed, missed])
                best[setup] = max(best[setup], observed-trace[-1])
            f.flush()
            totals.update(best)
            print(i, observed-base, *[best[rule] for rule in a.rules], flush=True)
    print(totals)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for field in ["archive", "binary", "output"]:
        p.add_argument(field, type=Path)
    p.add_argument("--rules", nargs="+", default=["S1B", "M1B"])
    p.add_argument("--rounds", type=int, default=30)
    p.add_argument("--starts", type=int, default=3)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--ids", type=int, nargs="+")
    p.add_argument("--relaxed", action="store_true")
    main(p.parse_args())
