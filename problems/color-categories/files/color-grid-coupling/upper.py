"""Create and verify an upper bound from aggregate counts only. No chart is published."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from statistics import mean
from subprocess import run

from grid import EDGES, baseline, cost, packing, survey, tv

SWEEPS = 96
BUDGET = 32


def solve(binary, h, edges, seed, sweeps=SWEEPS, budget=BUDGET):
    vocab = {t: i for i, t in enumerate(sorted(set().union(*h)))}
    cols = [sorted(vocab[t] for t in x.elements()) for x in h]
    m = len(cols[0])
    assert all(len(c) == m for c in cols)
    payload = [len(h), m, len(edges), *(x for e in edges for x in e),
               *(x for col in cols for x in col)]
    p = run([str(binary), str(seed), str(sweeps), str(budget)],
            input=" ".join(map(str, payload)), capture_output=True, text=True, check=True)
    trace = list(map(int, p.stderr.split()))
    lines = p.stdout.splitlines()
    chart = [list(map(int, line.split())) for line in lines[1:]]
    assert [sorted(c) for c in chart] == cols
    score = sum(cost(chart[i], chart[j]) for i, j in edges)
    assert score == int(lines[0]) == trace[-1]
    assert len(trace) == sweeps+1 and trace == sorted(trace, reverse=True)
    # This digest identifies a synthetic witness reproducible with this seed.
    digest = sha256(" ".join(str(x) for c in chart for x in c).encode("ascii")).hexdigest()
    return score, digest, trace


def controls(binary):
    from collections import Counter
    assert tv(Counter("BG"), Counter("BG")) == 0
    assert cost("BG", "BG") == 0 and cost("BG", "GB") == 2
    ring = [(0, 1), (1, 2), (2, 3), (3, 0)]
    for raw, answer in [(["AB"]*4, 0), (["AA", "BB", "CC", "DD"], 8),
                        (["AB", "AC", "AD", "BD"], 5)]:
        for seed in range(4):
            assert solve(binary, list(map(Counter, raw)), ring, seed, 3)[0] == answer


def main():
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("binary", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--starts", type=int, default=6)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--relaxed", action="store_true")
    p.add_argument("--minimum", type=int, default=10)
    args = p.parse_args()
    binary = args.binary.resolve()
    controls(binary)
    assert 0 < args.starts < 100 and args.minimum >= 2
    args.directory.mkdir(parents=True, exist_ok=False)
    with (args.directory/"cohorts.csv").open("x", newline="", encoding="utf-8") as cf, \
            (args.directory/"upper.csv").open("x", newline="", encoding="utf-8") as uf, \
            ThreadPoolExecutor(max_workers=args.jobs) as pool:
        cw, uw = (csv.writer(f, lineterminator="\n") for f in (cf, uf))
        cw.writerow(["language", "name", "speakers", "valid_responses", "complete", "included"])
        uw.writerow(["language", "m", "base", "observed", "sum_square_gaps", "packing",
                     "upper", "seed", "sha256", "chosen_squares",
                     *(f"run{r}" for r in range(args.starts))])
        summary = []
        for k, name, stats, m, h, observed in survey(args.archive, relaxed=args.relaxed):
            cw.writerow([k, name, stats["speakers"], stats["valid"], m, int(m >= args.minimum)])
            if m < args.minimum:
                continue
            b = baseline(h)
            raw, lb, chosen = packing(h)
            seeds = [100*k+r for r in range(args.starts)]
            jobs = [pool.submit(solve, binary, h, EDGES, seed) for seed in seeds]
            answers = [j.result() for j in jobs]
            best = min(range(len(seeds)), key=lambda j: answers[j][0])
            u, checksum, _ = answers[best]
            assert b+lb <= min(u, observed)
            uw.writerow([k, m, b, observed, raw, lb, u, seeds[best], checksum,
                         " ".join(map(str, chosen)), *(a[0] for a in answers)])
            uf.flush()
            summary.append((k, m, b, observed, lb, u))
            print(k, m, b, observed-b, lb, u-b, flush=True)
    _, m, b, o, lb, u = map(sum, zip(*summary))
    print("languages, people, base, observed, packing, upper", len(summary), m, b, o, lb, u)
    print("pooled fraction", lb/(o-b), (u-b)/(o-b))
    print("language mean fraction", mean(t/(v-s) for _, _, s, v, t, _ in summary),
          mean((q-s)/(v-s) for _, _, s, v, _, q in summary))


if __name__ == "__main__":
    main()
