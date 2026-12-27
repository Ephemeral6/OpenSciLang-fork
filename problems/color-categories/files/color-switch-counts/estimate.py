"""Estimate matched WCS switch rates using only the two matched histograms.
Uses wcs.py and bounds.py from the same directory. Python 3.9+, no dependencies.
"""
import argparse
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from random import Random
from statistics import mean

from wcs import MIN_EDGES, controls, edges_for, fmt, parse_archive, write_csv


def collect(path, relaxed, parity):
    selected = range(1 if parity else 2, 111, 2)
    groups = {}
    for i, _, stats, data in parse_archive(path, selected, relaxed):
        edges = edges_for(i, data, stats)
        if len(edges) >= MIN_EDGES:
            for e in edges:
                e["complete"] = e["m"] == stats["speakers"]
            groups[i] = edges
    return groups


def fit(groups):
    """Exact least squares with equal weight per language, using odd IDs only."""
    assert groups and all(i % 2 for i in groups)

    def avg(f):
        return mean(mean(f(e) for e in group) for group in groups.values())

    d, i, r = (avg(lambda e: e[t]) for t in ("D", "I", "R"))
    dd = avg(lambda e: (e["D"]-d)**2)
    ii = avg(lambda e: (e["I"]-i)**2)
    di = avg(lambda e: (e["D"]-d)*(e["I"]-i))
    dr = avg(lambda e: (e["D"]-d)*(e["R"]-r))
    ir = avg(lambda e: (e["I"]-i)*(e["R"]-r))
    det = dd*ii-di**2
    assert dd > 0 and det > 0
    b = dr/dd
    c, g = (dr*ii-ir*di)/det, (ir*dd-dr*di)/det
    return r, (r-b*d, b), (r-c*d-g*i, c, g)


def predict(D, I, U, params):
    r, (a, b), (x, c, g) = params

    def constrain(value):
        return min(U, max(D, value))

    return dict(D=D, I=I, mid=(D+U)/2, constant=r, reg_D=constrain(a+b*D),
                reg_DI=constrain(x+c*D+g*I), H=(D+I)/2)


def regression_control():
    points = [dict(D=d, I=i, R=F(1, 10) + d/2 + i/5)
              for d in (F(0), F(3, 100)) for i in (F(1, 10), F(2, 5))]
    params = fit({1: points, 3: points*3})
    assert params[2] == (F(1, 10), F(1, 2), F(1, 5))
    # Repeatedly sampling a whole language should not change that language's weight.
    assert fit({1: points[:2], 3: points[2:]}) == fit({1: points[:2], 3: points[2:]*3})


def score(groups, params):
    rows, worst = [], []
    peak = -1
    for i, edges in sorted(groups.items()):
        if not edges:
            continue
        errors = [dict((key, val-e["R"]) for key, val in
                       predict(e["D"], e["I"], e["U"], params).items()) for e in edges]
        item = dict(language=i, edges=len(edges))
        for key in errors[0]:
            item[key] = mean(abs(err[key]) for err in errors)
            item["sq_"+key] = mean(err[key]**2 for err in errors)
        rows.append(item)
        for e, err in zip(edges, errors):
            miss = abs(err["H"])
            if miss > peak:
                worst, peak = [], miss
            if miss == peak:
                worst.append((i, e["chips"], e["m"], e["switches"], e["minimum"],
                              fmt(e["I"]), fmt(e["R"]+err["H"])))
    return rows, worst


def report(test, params, resample=False):
    rows, worst = score(test, params)
    methods = [k for k in rows[0] if k not in ("language", "edges") and not k.startswith("sq_")]
    n = len(rows)
    print("Languages / edges:", n, sum(row["edges"] for row in rows))
    print("Largest H absolute error at (language, chips, n, changed, min, I, H):", worst)
    # Same draws for every method. Training coefficients stay fixed.
    if resample:
        rng = Random(20261227)
        draws = [[rng.randrange(n) for _ in range(n)] for _ in range(10_000)]
    print("method MAE RMSE mean(MAE_method - MAE_H) H_wins ties losses")
    for k in methods:
        mae = mean(row[k] for row in rows)
        rmse = sqrt(mean(row["sq_"+k] for row in rows))
        gaps = [row[k] - row["H"] for row in rows]
        losses = [row["language"] for row, gap in zip(rows, gaps) if gap < 0]
        print(k, fmt(mae), f"{rmse:.8f}", fmt(mean(gaps)), sum(g > 0 for g in gaps),
              gaps.count(0), losses)
        if resample and k != "H":
            values = list(map(float, gaps))
            diffs = sorted(sum(values[j] for j in draw)/n for draw in draws)
            print("  paired percentiles", *(f"{diffs[j]:.8f}" for j in (249, 9749)))
    return rows


def main():
    if not __debug__:
        raise SystemExit("Run without -O to retain checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--relaxed", action="store_true")
    parser.add_argument("--training-only", action="store_true")
    parser.add_argument("--errors", type=Path, help="new per-language test loss CSV path")
    args = parser.parse_args()
    controls()
    regression_control()
    train = collect(args.archive, args.relaxed, 1)
    params = fit(train)
    print("Odd training IDs:", len(train), "constant, D fit, D+I fit",
          fmt(params[0]), *[list(map(fmt, p)) for p in params[1:]])
    if args.training_only:
        report(train, params)
        return
    test = collect(args.archive, args.relaxed, 0)
    assert train.keys().isdisjoint(test)
    print("Even test IDs")
    scores = report(test, params, True)
    if args.errors:
        write_csv(args.errors, scores)
    print("Even test IDs, complete-response edges only")
    report({i: [e for e in es if e["complete"]] for i, es in test.items()}, params)


if __name__ == "__main__":
    main()
