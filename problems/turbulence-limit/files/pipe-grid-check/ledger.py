"""Complete comparison with the reported outputs of the target record.
The target folder is only read as text. Do not import or run its code.
"""
import csv
from decimal import Decimal
from pathlib import Path
import re
import sys

import numpy as np
from scipy.interpolate import CubicSpline, lagrange

from profiles import FIELDS, ORDER, data, read, vertex, write
from source import BUDGET


def numbers(line):
    return re.findall(r"(?<![\w.])[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?(?![\w.])", line)


def evaluate_at_zero(x, f):
    # Three Lagrange basis values at zero.
    u, v, w = x[:3]
    return (v*w/((u-v)*(u-w))*f[0] + u*w/((v-u)*(v-w))*f[1]
            + u*v/((w-u)*(w-v))*f[2])


def origin(x, f):
    return (f[1]/x[1]-f[0]/x[0])/(x[1]-x[0])


def ols(x, y, degree):
    z = np.vander(x, degree+1)
    return np.linalg.lstsq(z, y, rcond=None)[0]


def slope(x, u):
    h = np.diff(x)
    d = np.diff(u)/h
    return (d[:-1]*h[1:]+d[1:]*h[:-1])/(h[1:]+h[:-1])


def sign_controls(a):
    def three(a):
        v = []
        for j in [3, 5, 7]:
            k = np.argmax(a[:, j])
            v.append(vertex(a[k-1:k+2, 0], a[k-1:k+2, j])[1])
        return np.array([v[0], v[1], np.sqrt(v[2])])
    s = 1.0003
    positive = a*np.array([s, 1/s, s**-2, s**-2, s**-2, s**-2, s**-2, s**-4])
    negative = a*np.array([1, 1, 1, 1.00062, 1, 1, 1, 1])
    q = three(positive)/three(a)
    r = three(negative)/three(a)
    assert max(abs(q-1/s**2)) < 1e-12
    assert max(abs(r-[1.00062, 1, 1])) < 1e-12
    return q, r


def main(raw, folder, target):
    table, p = read(raw)
    with (folder/"sources.csv").open() as f:
        ours = {q["file"]: q["sha256"] for q in csv.DictReader(f)}
    expected = {}
    for s in (target/"sha256.txt").read_text(encoding="utf8").splitlines():
        val, name = s.split()
        expected[name] = val
    assert ours == expected and len(ours) == 23
    with (folder/"scale.csv").open() as f:
        scale = {(q["family"], q["case"]): float(q["inferred"]) for q in csv.DictReader(f)}
    with (folder/"moments.csv").open() as f:
        moments = {(q["case"], q["field"]): q for q in csv.DictReader(f)}
    rows, walls, panels, ratios, tests = [], [], [], [], []
    logs = {k: (target/(k+".log")).read_text(encoding="utf8").splitlines()
            for k in ("gap", "gap2", "gap3", "gap4", "gap5", "control")}

    def log(file, n, test, case, independent, part=None):
        text = logs[file][n]
        actual = numbers(text if part is None else part)
        assert len(actual) == len(independent), (file, n, text, actual, independent)
        for j, (value, token) in enumerate(zip(independent, actual)):
            unit = float(Decimal(1).scaleb(Decimal(token).as_tuple().exponent))
            error = abs(float(value)-float(token))
            row = dict(log=file, line=n+1, item=j+1, test=test, case=case, calculated=value,
                       last_unit=unit, abs_diff=error, last_units=error/unit)
            rows.append(row)
            if error > unit*.5000001:
                print("outside displayed rounding", row)

    def from_moment(k, field, key):
        return float(moments[k, field][key])

    def find(file, head):
        return next(i for i, s in enumerate(logs[file]) if s.startswith(head))

    q, r = sign_controls(p["C-L"])
    for n, v in enumerate([q, r]):
        line = logs["control"][n]
        log("control", n, "injection", "C-L", v, line[line.index("uz2"):])
    rules = []
    for i, k in enumerate(ORDER):
        a, b = p[k], table[k]
        y, u, _, z, radial, azim, stress, pressure = a.T
        energy = z+radial+azim
        def m(field, key):
            return from_moment(k, field, key)
        j = int(m("zz", "index1"))-1
        zz = m("zz", "peak")
        log("gap", i+1, "axial", k, [b[5], zz, b[5]-zz, b[6], m("zz", "loc"), j, b[5]/zz])
        group = []
        for name in ("rr", "tt", "zr", "pp"):
            group.extend(m(name, col) for col in ("table_peak", "peak", "dpeak", "table_loc", "loc"))
        log("gap", find("gap", "Other peaks")+1+i, "other", k, group)
        log("gap", find("gap", "Wall values")+1+i, "superseded", k,
            [b[11], 2*z[0]/y[0]**2, b[12], 2*energy[0]/y[0]**2, b[29], pressure[0],
             b[4], u[-1], y[-1], b[1]])
        factors = [(m(key, "table_peak")/m(key, "peak"))**(2/FIELDS[key][2])
                   for key in ("zz", "tt", "rr", "zr", "pp")]
        log("gap2", 1+i, "normalization", k, factors)
        sub = y[1:-1]
        ix = (.2*b[1] < sub) & (sub < .8*b[1])
        resid = 1.-stress[1:-1]-slope(y, u)
        estimate = 1/np.linalg.lstsq(sub[ix, None], resid[ix], rcond=None)[0][0]
        log("gap2", find("gap2", "== (1b)")+1+i, "total_stress", k,
            [b[1], estimate, estimate/b[1]])
        if "2021-"+k in p:
            values = [from_moment("2021-"+k, n, key) for n, key in
                      (("zz", "peak"), ("zz", "loc"), ("tt", "peak"))]
            log("gap2", find("gap2", "legacy "+k+":"), "old_profile", k, values+[b[5], b[6], b[23]])

        x, f = y[j-2:j+3]-y[j], z[j-2:j+3]
        c2, c1, c0 = ols(x, f, 2)
        fine = np.linspace(x[1], x[3], 20001)
        quartic = lagrange(x, f)
        cubic = CubicSpline(y[:60]-y[j], z[:60])
        j2 = int(np.argmax(z[1:]))+1
        v = [z[j], zz, vertex(np.log(y[j-1:j+2]), z[j-1:j+2])[1],
             c0-c1*c1/(4*c2), np.max(quartic(fine)), np.max(cubic(fine)),
             vertex(y[j2-1:j2+2], z[j2-1:j2+2])[1]]
        log("gap2", find("gap2", "case  ")+1+i, "variants", k, b[5]-np.array(v))
        panels.append(dict(case=k, **dict(zip(("node", "three", "log", "five", "quartic", "cubic", "omit"),
                                              b[5]-np.array(v)))))

        def leading(x, f):
            return evaluate_at_zero(x[:3], f[:3]/x[:3]**2)
        zx, kx = leading(y, z), leading(y, energy)
        pp = evaluate_at_zero(y, pressure)
        r2 = (b[1]-y[-3:])**2
        center = ols(r2, u[-3:], 1)[1]
        vals = [b[11], zx, b[11]/zx, b[12], kx, b[12]/kx]
        a12, a13 = origin(y, z), origin(y, energy)
        vals5 = [b[11], a12, b[11]-a12, b[12], a13, b[12]-a13, origin(y[1:], energy[1:])]
        if k in BUDGET:
            spend = np.array(data(raw/BUDGET[k]), float)
            yt, kt = spend[:, 0], spend[:, 5]
            lead = leading(yt, 2*kt)
            vals += [lead, b[12]/lead]
            vals5 += [origin(yt, 2*kt)]
        log("gap3", i+1, "extrapolation", k, vals+[b[29], pp, b[29]-pp, b[4], center, b[4]-center])
        walls.append(dict(case=k, delta12=b[11]-a12, delta13=b[12]-a13, delta30=b[29]-pp,
                          delta5=b[4]-center, coeff12=a12, coeff13=a13, pw=pp,
                          Ucenter=center, Re_stress=estimate))
        rule = [2*v/x**2 for x, v in zip(y[:3], z[:3])]
        rule += [2*a12, 2*ols(y[:3], z[:3], 2)[0],
                 2*ols(np.r_[0., y[:3]], np.r_[0., z[:3]], 2)[0]]
        rules.append(b[11]/np.array(rule))
        line_no = find("gap5", "col12, col13")+1+i
        log("gap5", line_no, "wall_values", k, vals5, logs["gap5"][line_no].replace("rows 2-3", "rows"))
    for j in range(6):
        s = logs["gap5"][j]
        log("gap5", j, "wall_trials", "all", np.stack(rules)[:, j], s[s.index("B:"):])

    for i, (k, src) in enumerate(BUDGET.items()):
        a, b = p[k], table[k]
        spend = np.array(data(raw/src), float)
        yt, kt = spend[:, 0], spend[:, 5]
        energy = .5*a[:, 3:6].sum(1)
        # Interpolate to printed y+ and separately compare by cell order.
        n = np.searchsorted(a[:, 0], yt)
        t = (yt-a[n-1, 0])/(a[n, 0]-a[n-1, 0])
        s = t*energy[n]+(1-t)*energy[n-1]
        max_rel = max(abs(kt/s-1))
        ratio = yt/a[1:-1, 0]
        rel = kt/energy[1:-1]-1
        loc, height = [float(next(v[key] for v in csv.DictReader(
            (folder/"budgets.csv").read_text().splitlines()) if v["case"] == k))
                       for key in ("prod_location", "production")]
        header = (raw/src).read_text(encoding="utf8").splitlines()[1]
        quoted = float(re.search(r"R/nu = ([.\d]+)", header).group(1))
        log("gap2", find("gap2", "tke "+k+":"), "TKE", k,
            [max_rel, max(abs(1-1/ratio)), height, loc, b[7], b[8], quoted])
        values = [np.median(ratio), min(ratio), max(ratio)]
        values.extend(rel[np.argmin(abs(yt-x))] for x in (1., 15., 100., yt[-1]*.5))
        line = logs["gap4"][i]
        stripped = re.sub(r"~?[.\d]+:", ":", line)
        log("gap4", i, "same_index", k, values, stripped)
        med = values[0]
        inferred = scale["profile", k]*med
        half = np.argmin(abs(yt-.5*scale["budget", k]))
        ratios.append(dict(case=k, median_ratio=med, global_anchor=b[1]*med,
                           profile_anchor=inferred, budget_direct=scale["budget", k],
                           header=quoted, max_relative_interpolated=max_rel,
                           near_half_end=values[-1], near_half_R=rel[half],
                           cell_half_R=half+2))
    write(folder/"audited.csv", rows)
    write(folder/"wall.csv", walls)
    write(folder/"variants.csv", panels)
    write(folder/"anchors.csv", ratios)
    for test in dict.fromkeys(v["test"] for v in rows):
        cases = [v for v in rows if v["test"] == test]
        tests.append(dict(test=test, log=cases[0]["log"], n=len(cases),
                          max_last_units=max(v["last_units"] for v in cases),
                          outside=sum(v["last_units"] > .5000001 for v in cases)))
    write(folder/"comparison.csv", tests)
    print("compared", len(rows), "outside", sum(r["outside"] for r in tests))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
