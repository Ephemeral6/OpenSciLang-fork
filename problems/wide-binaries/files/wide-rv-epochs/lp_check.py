"""Optional direct LP check for amplitudes.csv, with no pairwise elimination.
Uses audit.py's alternate orbit and transit code and the tabulated motion limits.
Requires SciPy. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from pathlib import Path

from audit import close, cross, curve, rv
from data import HERE, SID, by_pair, check, load, read, unique
from scipy.optimize import linprog


def solve(bands, cost, alpha=None, k=None, extra=0):
    # Variables: two velocities at the reference epoch, alpha, k, extra.
    rows, limits = [], []
    for a, b, u, x, s, pad, extra_factor in bands:
        for h in (-1, 1):
            rows.append([a * h, b * h, u * h, -s, -extra_factor])
            limits.append(pad + h * x)
    bounds = [(None, None)] * 2 + [(alpha, alpha), (0, k), (0, extra)]
    result = linprog(cost, A_ub=rows, b_ub=limits, bounds=bounds, method="highs")
    check(result.status in (0, 2), "unexpected LP failure")
    return result.x if result.success else None


def verify(bands, target, joint=False):
    least = [0, 0, 0, 1, 0]
    best = solve(bands, least)
    close(best[2], target["alpha_min"])
    close(best[3], target["k_min"])
    close(solve(bands, least, alpha=1)[3], target["k_one"])
    for k in (3, 5):
        for sign, label in [(1, "low"), (-1, "high")]:
            v = solve(bands, [0, 0, sign, 0, 0], k=k)
            cell = target[label + str(k)]
            check((v is None) == (not cell), "amplitude feasibility")
            if cell:
                close(v[2], cell)
        if not joint and target["test"] != "paired":
            b = solve(bands, [0, 0, 0, 0, 1], k=k, extra=None)
            close(b[4], target["extra" + str(k)])


def run(folder, out, files):
    sel, data = load(folder, files)
    pair = by_pair(out / "pairs.csv")
    key = lambda r: (int(r["row1"]), r["test"])
    target = unique(read(out / "amplitudes.csv"), key)
    stars = unique(read(out / "stars.csv"), lambda r: (int(r["row1"]), int(r["star"])))
    count = 0
    for j in sorted(sel.flips):
        one, two = [
            [
                r
                for r in data["epoch"].values()
                if int(r[SID]) == sel.keys[j, i]
                and r["rv_invalid_reason"] == "0"
                and rv(r)[1] > 0
            ]
            for i in (1, 2)
        ]
        p, q = [0.5 + float(stars[j, i]["Ji"]) for i in (1, 2)]
        orbit = data["orbit"][sel.keys[j, 1]]

        def first(x, orbit=orbit, p=p):
            return (1, 0, curve(orbit, x), *rv(x), p, 1)

        a = [first(x) for x in one]
        verify(a, target[j, "first"])
        count += 1
        if j == 1580247:
            check(not two, "second star")
            continue
        both = cross(one, two)
        b = [(0, 1, 0, *rv(y), q, 0) for y in two]
        c = [(-1, 1, 0, 0, 0, float(pair[j]["D"]), 0)]
        for x, y in both:
            v, s = rv(x)
            w, t = rv(y)
            c.append((-1, 1, -curve(orbit, x), w - v, s + t, 1 + float(pair[j]["J"]), 0))
        verify([first(x) for x, _ in both], target[j, "matched_first"])
        verify(c, target[j, "paired"])
        verify(a + b + c, target[j, "first"], joint=True)
        for row in read(out / "joint.csv"):
            fit = solve(a + b + c, [0, 0, 0, 1, 0], alpha=float(row["alpha"]), k=float(row["k"]))
            check((fit is not None) == bool(int(row["joint"])), "joint feasibility")
        count += 3
    check(count == 5 and len(target) == 4, "LP count")
    print("Direct LP checks passed: four fits and the simultaneous test.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--files", type=Path, default=HERE.parent)
    args = parser.parse_args()
    run(args.folder, args.out, args.files)
