"""Sensitivity checks for extraction, normalization and row assignments."""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

from profiles import FIELDS, ORDER, read, vertex, write


def faces(x):
    # Invert the hypothesis that center samples are arithmetic means of
    # their two bounding faces. Assume zero position and moment at the wall.
    z = np.empty(len(x)+1)
    z[0] = 0.
    for i, u in enumerate(x):
        z[i+1] = 2*u-z[i]
    assert np.max(abs(.5*(z[1:]+z[:-1])-x)) < 1e-10
    return z


def quadratic(x, value):
    k = np.argmax(value)
    assert 0 < k < len(x)-1
    return vertex(x[k-1:k+2], value[k-1:k+2])


def methods(x, y, field):
    j = np.argmax(y)
    u, v = x[j-1:j+2], y[j-1:j+2]
    q, h = vertex(u, v)
    yield "y", q, h
    yield "node", x[j], y[j]
    q1, h1 = vertex(np.log(u), v)
    yield "log_y", np.exp(q1), h1
    q2, h2 = vertex(np.array([-1., 0., 1.]), v)
    yield "index", np.interp(q2, [-1., 0., 1.], u), h2
    q3, h3 = vertex(u, np.sqrt(v))
    yield "root_squared", q3, h3*h3
    for name, interpolator in [("cubic", CubicSpline), ("pchip", PchipInterpolator)]:
        p = interpolator(x, y)
        roots = p.derivative().roots(extrapolate=False)
        xs = np.r_[u, roots[(roots >= u[0]) & (roots <= u[2])]]
        idx = np.nanargmax(p(xs))
        yield name, xs[idx], float(p(xs[idx]))
    for n in (5, 7, 9):
        ids = slice(j-n//2, j+n//2+1)
        z = x[ids]-x[j]
        a, b, c = np.polyfit(z, y[ids], 2)
        if a < 0 and min(z) <= -b/(2*a) <= max(z):
            yield "ols"+str(n), x[j]-b/(2*a), c-b*b/(4*a)
    # Absolute maximum of every consecutive 3-point concave interpolant
    # evaluated only between its outer neighbors.
    valid = []
    for i in range(1, len(x)-1):
        try:
            k, p = vertex(x[i-1:i+2], y[i-1:i+2])
        except ValueError:
            continue
        if x[i-1] <= k <= x[i+1]:
            valid.append((p, k))
    a, b = max(valid)
    yield "any_local_max", b, a
    if field in ("rr", "zr"):
        xf, yf = faces(x), faces(y)
        assert np.all(np.diff(xf) > 0)
        k, v = quadratic(xf, yf)
        yield "face", k, v


def align(peaks, table):
    rows = []
    # Assignment check with all 15 profile files, each matched to each row.
    for source, record in peaks.items():
        for target, tab in table.items():
            def scores(keys):
                ratios = np.array([record[k][1]/tab[FIELDS[k][1]-1] for k in keys])
                powers = np.array([FIELDS[k][2] for k in keys])
                loc = np.array([record[k][0]/tab[FIELDS[k][1]] for k in keys])
                # Divide the moment by g^power and multiply the position by g.
                d = np.log(ratios)/powers
                c = -np.log(loc)
                # Exact minimax in log velocity units, for amplitudes alone
                # or jointly with locations. Midrange solves both.
                scale = .5*(max(d)+min(d))
                allz = np.r_[d, c]
                return (np.max(abs(ratios-1)), np.exp(scale), np.ptp(d)/2,
                        np.ptp(allz)/2, np.max(abs(loc-1)))
            u = dict(profile=source, target=target)
            for suffix, keys in [("all", list(FIELDS)), ("centered", ["zz", "tt", "pp"])]:
                for label, score in zip(("max_rel", "g_opt", "radius_log", "joint_log",
                                         "max_loc_rel"), scores(keys)):
                    u[label+"_"+suffix] = score
            rows.append(u)
    return rows


def main(raw, folder):
    table, p = read(raw)
    with (folder/"scale.csv").open() as f:
        scales = {v["case"]: float(v["inferred"]) for v in csv.DictReader(f)
                  if v["family"] == "profile"}
    cases, changed, peaks = [], [], {}
    for code, a in p.items():
        tab = table.get(code, np.full(36, np.nan))
        g = tab[1]/scales[code]
        peaks[code] = {}
        for field, (j, m, power) in FIELDS.items():
            x, v = a[:, 0], a[:, j-1]
            baseline = None
            for kind, y, h in methods(x, v, field):
                if kind == "y":
                    baseline = y, h
                    peaks[code][field] = baseline
                cases.append(dict(case=code, field=field, method=kind, y=y, height=h,
                                  peak_residual=tab[m-1]-h, y_residual=tab[m]-y))
            y, h = baseline
            if code in table:
                changed.append(dict(case=code, field=field, power=power,
                                    Re_grid=scales[code], Re_global=tab[1], g=g,
                                    g_height=(h/tab[m-1])**(1/power), g_loc=tab[m]/y,
                                    dbase=tab[m-1]-h, dconverted=tab[m-1]-h/g**power,
                                    dloc_base=tab[m]-y, dloc_converted=tab[m]-g*y))
    write(folder/"extraction.csv", cases)
    write(folder/"normalized.csv", changed)
    assignments = align(peaks, table)
    write(folder/"assignments.csv", assignments)
    for code in ("C", "F"):
        print(code, "at measured scale")
        for r in changed:
            if r["case"] == code:
                print(r["field"], r["g"], r["g_height"], r["g_loc"], r["dconverted"])
        rows = [v for v in assignments if v["target"] == code]
        for key in ("max_rel_all", "radius_log_centered", "joint_log_all"):
            print(key, min((v[key], v["profile"]) for v in rows))
    for field in ("rr", "zr"):
        val = [abs(v["peak_residual"]) for v in cases
               if v["method"] == "face" and v["field"] == field
               and v["case"] in ORDER and v["case"] not in ("C", "F")]
        print(field, max(val))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
