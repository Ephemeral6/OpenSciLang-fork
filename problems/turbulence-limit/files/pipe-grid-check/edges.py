"""Scale checks without the analytic stretching formula."""
import csv
from decimal import Decimal
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

import numpy as np

from profiles import ORDER, data, read, write
from source import BUDGET, PROFILES


def ends(txt):
    x = Decimal(txt)
    h = F(Decimal(1).scaleb(x.as_tuple().exponent))/2
    return F(x)-h, F(x)+h


def bounds(three, missing):
    # Last three *center* samples. Near the axis assume nondecreasing
    # cell widths whose increments are nonnegative and nonincreasing.
    # p averages two widths. q averages two increments of width.
    lows, highs = [], []
    for a, b, c in product(*(ends(x) for x in three)):
        p, q = c-b, c-2*b+a
        low = c+(missing+F(1, 2))*p
        high = low+(F(missing**2, 2)+missing+F(1, 4))*q
        lows.append(low)
        highs.append(high)
    # Allow extra rounding of normalized radial coordinates (ten significant
    # digits near r/R=1). A separate error allowance is added by the caller.
    return min(lows), max(highs)


def main(raw, out):
    t, _ = read(raw)
    with (out/"scale.csv").open() as f:
        scale = {(v["family"], v["case"]): float(v["inferred"]) for v in csv.DictReader(f)}
    rows = []
    for label, sources, missing in [("profile", PROFILES, 1), ("budget", BUDGET, 2)]:
        for k, path in sources.items():
            y = [r[0] for r in data(raw/path)]
            a, b = bounds(y[-3:], missing)
            # Even 5e-11 of a radius up to 13000 gives <1e-6. The sum
            # of absolute coefficients is 1+2(m+.5)+4(.5m^2+m+.25) <=23.
            lower, upper = float(a)-.000025, float(b)+.000025
            h = scale[label, k]
            assert lower <= h <= upper
            match = int(lower <= t[k][1] <= upper) if k in ORDER else ""
            rows.append(dict(family=label, case=k, omitted_center=missing,
                             y2=y[-3], y1=y[-2], y0=y[-1], lower=lower, upper=upper,
                             grid_result=h, table_inside=match))
    write(out/"edges.csv", rows)
    checks = []
    for ref in ("C-L", "C-LL"):
        # The ranges of all individual ratios include rounding in both files.
        for name, file, shift in [("profile", PROFILES["C"], 0), ("budget", BUDGET["C"], 1)]:
            target = [ends(r[0]) for r in data(raw/file)]
            other = [ends(r[0]) for r in data(raw/PROFILES[ref])][shift:shift+len(target)]
            assert len(other) == len(target)
            ratio = [(x/h, y/l) for (x, y), (l, h) in zip(target, other)]
            lo = float(max(x for x, _ in ratio))*t[ref][1]
            hi = float(min(y for _, y in ratio))*t[ref][1]
            checks.append(dict(family=name, reference=ref, n=len(ratio), low=lo, high=hi,
                               possible=int(lo <= hi), global_match=int(lo <= t["C"][1] <= hi)))
    write(out/"relative.csv", checks)
    print(*checks, sep="\n")
    # Synthetic controls on width increments. With constant step of width
    # the upper formula is exact. With equal widths both formulas are exact.
    for step in (0, 1):
        d = np.arange(8)*step+3
        nodes = np.r_[0, np.cumsum(d)]
        centers = (nodes[:-1]+nodes[1:])/2
        for n in (1, 2):
            vals = [f"{y:.8f}" for y in centers[-n-3:-n]]
            a, b = bounds(vals, n)
            total = int(nodes[-1])
            assert a <= total <= b and b-total < F(1, 10**6)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
