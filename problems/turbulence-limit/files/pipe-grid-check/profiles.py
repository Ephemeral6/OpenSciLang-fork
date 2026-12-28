"""Extract all reported fluctuation peaks by rational divided differences.
Input units: y+ and the normalized moments of the Sapienza pipe database.
"""
import csv
from fractions import Fraction as F
import hashlib
from pathlib import Path
import sys

import numpy as np

from source import FILES, GLOBAL, PROFILES

ORDER = ["B", "C", "C-FY", "C-L", "C-LL", "D", "E", "F", "G"]
RE = dict(zip(ORDER, [495.6, 1132.2, 1132.2, 1132.3, 1131., 1972., 3026.8, 6006.4, 12054.5]))
RE.update(zip(["2021-"+s for s in "ABCDEF"], [180.3, 495.3, 1136.6, 1976., 3028.1, 6019.4]))
# Profile column (one-based), summary column (one-based), velocity power.
FIELDS = {"zz": (4, 6, 2), "rr": (5, 22, 2), "tt": (6, 24, 2),
          "zr": (7, 26, 2), "pp": (8, 31, 4)}


def data(path):
    return [s.split() for s in path.read_text(encoding="utf-8").splitlines()
            if s.strip() and s.lstrip()[0] not in "#%"]


def read(raw):
    glob = data(raw/GLOBAL)
    assert len(glob) == 9 and all(len(r) == 36 for r in glob)
    table = {k: np.array([float(x) if x != "-" else np.nan for x in r])
             for k, r in zip(ORDER, glob)}
    return table, {k: np.array(data(raw/v), dtype=float) for k, v in PROFILES.items()}


def write(path, vals):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(vals[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(vals)


def vertex(x, f):
    # f(t) = f1 + B(t-x1) - A(t-x1)^2, A > 0
    L, H = x[1]-x[0], x[2]-x[1]
    assert L > 0 and H > 0
    slope_l, slope_r = (f[1]-f[0])/L, (f[2]-f[1])/H
    A = (slope_l-slope_r)/(L+H)
    B = slope_l-A*L
    if A <= 0:
        raise ValueError("no concave maximum")
    return x[1]+B/(2*A), f[1]+B**2/(4*A)


def checks():
    x = [F(8), F(11), F(15)]
    a, h = F("11.75"), F("7.875")
    y = [h-F(1, 8)*(t-a)**2 for t in x]
    assert vertex(x, y) == (a, h)
    assert vertex([2*t for t in x], [z/4 for z in y]) == (2*a, h/4)
    assert vertex([F(0), F(1), F(2)], y)[1] != h
    try:
        vertex(x, [-f for f in y])
    except ValueError:
        return
    raise AssertionError("accepted convex input")


def index(A, j, lo=-np.inf, hi=np.inf):
    ix = np.flatnonzero((A[:, 0] >= lo) & (A[:, 0] <= hi))
    return int(ix[A[ix, j].argmax()])


def measure(raw, table, profiles):
    out = []
    for key, A in profiles.items():
        assert A.shape[1] == 8 and np.all(np.diff(A[:, 0]) > 0)
        rawrows = data(raw/PROFILES[key])
        for field, (col, dest, power) in FIELDS.items():
            k = index(A, col-1)
            if col == 4:
                for lo, hi in [(5, 40), (3, 50), (8, 30), (10, 20)]:
                    assert k == index(A, col-1, lo, hi)
            assert 0 < k < len(A)-1
            def triple(j):
                return [F(rawrows[i][j]) for i in range(k-1, k+2)]
            x, f = triple(0), triple(col-1)
            xp, fp = vertex(x, f)
            assert x[0] <= xp <= x[2] and fp >= f[1]
            # Independent solution in a shifted coordinate via a linear system.
            X = A[k-1:k+2, 0]-A[k, 0]
            a, b, c = np.linalg.solve(np.vander(X, 3), A[k-1:k+2, col-1])
            err = abs(float(fp)-(c-b*b/(4*a)))
            assert err < 1e-11 and abs(float(xp)-(A[k, 0]-b/(2*a))) < 1e-7
            t = table.get(key, np.full(36, np.nan))
            tar, pos = t[dest-1:dest+1]
            out.append(dict(case=key, Re_doc=RE[key], Re_summary=t[1], rows=len(A),
                            field=field, column=dest, power=power, index1=k+1,
                            node=float(x[1]), sampled=float(f[1]), loc=float(xp), peak=float(fp),
                            table_loc=pos, table_peak=tar, dloc=pos-float(xp),
                            dpeak=tar-float(fp), relative=tar/float(fp)-1, solve_error=err))
    return out


def main(raw, folder):
    checks()
    files = []
    for name in FILES:
        b = (raw/name).read_bytes()
        files.append(dict(file=name, size=len(b), sha256=hashlib.sha256(b).hexdigest()))
    write(folder/"sources.csv", files)
    t, p = read(raw)
    rows = measure(raw, t, p)
    write(folder/"moments.csv", rows)
    for k in ORDER:
        v = [u for u in rows if u["case"] == k]
        print(k, round(t[k][1], 6), round(v[0]["peak"], 9),
              "height", ["%.3g" % u["dpeak"] for u in v],
              "position", ["%.3g" % u["dloc"] for u in v])


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
