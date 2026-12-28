"""Stress the display assumptions and check the regression by scalar formulas."""
import csv
from pathlib import Path
import sys

import numpy as np

from regression import (DATA, PRINTED, STEP, CENTER, line_points, fit_design,
                        symbol_box, region, strips, write)


def independent(x, y):
    # Centered cross-products rather than pinv, QR or normal equations.
    mean = sum(x)/len(x)
    xx = sum((q-mean)**2 for q in x)
    B = -sum((q-mean)*z for q, z in zip(x, y))/xx
    A = sum(y)/len(y)+mean*B
    se = np.sqrt(sum((z-A+B*q)**2 for q, z in zip(x, y))/(len(x)-2)/xx)
    return np.array([A, B, se])


def synthetic():
    design = fit_design(PRINTED)
    D, _, _, rms, unit = design
    x = -D[:, 1]
    # Two exactly known endpoints, then a contradiction at the midpoint.
    xa = np.linspace(.125, .375, 3)
    ya = 10-20*xa
    exact = strips(xa, ya, 0.)
    broken = strips(xa, ya+[0., .01, 0.])
    assert np.array_equal(exact, [20., 20., 10., 10.])
    assert broken[0] > broken[1]
    # Known residual orthogonal to 1 and x. Construct SE(B)=.75.
    r = np.array([x[1]-x[2], x[2]-x[0], x[0]-x[1], 0., 0., 0.])
    r *= .75/(unit*np.sqrt(r @ r))
    t = D @ [9., 18.]+r
    assert max(abs(independent(x, t)-[9., 18., .75])) < 1e-12
    snapped = np.rint(2*(CENTER+t/STEP))/2
    for shift in (-20.477, 0., 20.477):
        result = symbol_box(snapped+shift, *design, .26)
        assert result["se_B_min"] <= .75 <= result["se_B_max"]
        assert result["B_low"] <= 18 <= result["B_high"]
        assert result["se_B_min"] > .5
    assert abs(rms**2-sum(x**2)/6) < 1e-14


def main(local, out):
    synthetic()
    a, b = [np.load(local/(side+".npz")) for side in ("a", "b")]
    design = fit_design(PRINTED)
    rms = design[3]
    rows = []
    for j, row in enumerate(DATA):
        xa, ya, _ = line_points(a, "a", j)
        xb, yb, _ = line_points(b, "b", j)
        X, Y = np.r_[xa, xb], np.r_[ya, yb]
        for tol in (.25, .26, .30, .50, 1., 2., 3., 4.):
            L, U, lo, hi = strips(X, Y, tol)
            full = region(row, X, Y, rms, tol)
            short = region(row, X, Y, rms, tol, extra=(row[0] != "200"))
            limits = symbol_box(a["mark"+str(j)][:, 1], *design, tol)
            rows.append(dict(y=row[0], tol=tol, line_B_lo=L, line_B_hi=U,
                             line_A_lo=lo, line_A_hi=hi,
                             all_fields=int(full is not None), except_200_percent=int(short is not None),
                             marker_se_B_lo=limits["se_B_min"], marker_se_B_hi=limits["se_B_max"]))
    write(out/"sensitivity.csv", rows)
    with (out/"examples.csv").open() as f:
        examples = list(csv.DictReader(f))
    with (out/"feasible.csv").open() as f:
        cases = [e for e in csv.DictReader(f) if e["witness_tol"]]
    tested = []
    for e in cases:
        part = [r for r in examples if r["y"] == e["y"] and r["design"] == e["design"]]
        assert "".join(r["case"] for r in part) == "BCDEFG"
        x = np.array([float(r["Re_tau"])**(-.18) for r in part])
        y = np.array([float(r["candidate"]) for r in part])
        A, B, s = independent(x, y)
        ref = np.array([float(e[k]) for k in ("A", "B", "se_B")])
        gap = max(abs([A, B, s]-ref))
        assert gap < 1e-10
        if e["y"] == "200":
            centers = np.rint(2*(a["mark4"][:, 1]-20.477))/2
            assert max(abs(CENTER+y/STEP-centers)) < .25000001
            assert 2.33 < 100*s/B < 2.34
        tested.append(gap)
    print("scalar checks", len(tested), "largest discrepancy", max(tested))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
