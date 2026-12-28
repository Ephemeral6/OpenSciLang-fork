"""Calibrate both axes independently of the height and position under test."""
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

CASES = "BCDEFG"
LABELS = dict(zip(CASES, [500, 1140, 2000, 3000, 6000, 12000]))
XLOG = np.log10([i*10.**j for j in range(4) for i in range(1, 10)]+[10000.])
YVAL = np.arange(0., 15., 2.)
Q = .25


def write(file, rows):
    with file.open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def grid(n):
    i = np.arange(n+1, dtype=float)
    f = (.05*i+(.4*np.pi*i)**(4/3)*(i/40)**2)/(1+(i/40)**2)
    return (f[1:]+f[:-1])/(2*f[-1])


def inputs(prior, dns, scratch):
    def read(file):
        with file.open() as f:
            return list(csv.DictReader(f))
    sources = {r["file"]: r["sha256"] for r in read(prior/"sources.csv")}
    scale = {r["case"]: float(r["inferred"]) for r in read(prior/"scale.csv")
             if r["family"] == "profile"}
    def data(file):
        body = (dns/file).read_bytes()
        assert hashlib.sha256(body).hexdigest() == sources[file]
        return np.array([[float(t) if t != "-" else np.nan for t in row.split()]
                         for row in body.decode().splitlines() if row.strip()
                         and row.lstrip()[0] not in "#%"])
    table = data("stat_2025/flowprop_2025.dat")
    t = dict(zip(CASES, table[[0, 1, 5, 6, 7, 8]]))
    p = {k: data(f"stat_new/Pipe_profiles_Retau{code}.dat") for k, code in LABELS.items()}
    with np.load(scratch/"markers.npz") as z:
        marks = {k: z[k] for k in z.files}
    f = {}
    for k in CASES:
        frac = grid(len(p[k])+1)
        keep = frac*t[k][1] >= 1
        assert np.array_equal(keep, frac*scale[k] >= 1)
        assert np.array_equal(keep[:-1], p[k][:, 0] >= 1)
        assert sum(keep) == len(marks[k])
        f[k] = frac[keep]
        p[k] = p[k][keep[:-1]]
        assert len(p[k])+1 == len(f[k])
    return marks, t, p, f, scale


def minimax(A, obs):
    """Chebyshev fit. The first two columns are intercept and slope.
    A third column, if present, multiplies nonnegative curvature magnitude.
    """
    n, d = A.shape
    c = np.r_[np.zeros(d), 1.]
    constraint = np.vstack([np.c_[A, -np.ones(n)], np.c_[-A, -np.ones(n)]])
    result = linprog(c, A_ub=constraint, b_ub=np.r_[obs, -obs],
                     bounds=[(None, None), (1e-6, None)]+[(0, None)]*(d-1),
                     options={"primal_feasibility_tolerance": 1e-9})
    assert result.success, result.message
    err = max(abs(A @ result.x[:-1]-obs))
    assert abs(err-result.fun) < 1e-6
    # Dual witness: sum |weights| <= 1, weighted intercept/slope cancel.
    dual = result.ineqlin.marginals
    weights = dual[:n]-dual[n:]
    assert np.sum(abs(weights)) <= 1+1e-7
    assert np.max(abs(A[:, :2].T @ weights)) < 1e-6
    assert np.max(A[:, 2:].T @ weights, initial=0.) < 1e-6
    assert abs(weights @ obs-err) < 1e-6
    return err, result.x[:-1], weights


def design(x):
    return np.c_[np.ones(len(x)), x]


def coordinate_bounds(marks, f, case, others, tol):
    # log10(y+) = u X + v. Markers impose
    # u(X-d)+v <= log10(f)+log10(Re) <= u(X+d)+v.
    groups = list(others)
    dim = 2+len(groups)
    def block(coords, rhs, group=None):
        A = np.zeros((len(coords), dim))
        A[:, 0] = coords
        A[:, 1] = 1.
        if group is not None:
            A[:, groups.index(group)+2] = -1.
        D = np.vstack([A, -A])
        D[:, 0] -= tol
        return D, np.r_[rhs, -rhs]
    pairs = [block(marks["xt"], XLOG)]
    for k in groups:
        pairs.append(block(marks[k][:, 0], np.log10(f[k]), k))
    lo = np.zeros(dim)
    lo[groups.index(case)+2] = 1.
    result = []
    for c in (lo, -lo):
        fit = linprog(c, A_ub=np.vstack([v[0] for v in pairs]),
                      b_ub=np.concatenate([v[1] for v in pairs]),
                      bounds=[(1e-6, None)]+[(None, None)]*(dim-1),
                      options={"primal_feasibility_tolerance": 1e-10,
                               "dual_feasibility_tolerance": 1e-10})
        assert fit.success, fit.message
        result.append(10**(lo @ fit.x))
    return result


def main(prior, dns, scratch, out):
    marks, t, p, f, scale = inputs(prior, dns, scratch)
    # Candidate affine map from the drawn rectangle. Last G center sets
    # the right-hand edge. The tick-only fits below do not assume that edge.
    right = f["G"][-1]*t["G"][1]
    sx, sy = 2214.5/np.log10(right), 1328.5/14
    assert np.max(abs(marks["xt"]-402.5-sx*XLOG)) <= Q
    assert np.max(abs(marks["yt"]-329-sy*YVAL)) <= Q
    tests, bounds, controls, witnesses = [], [], [], []
    for k in CASES:
        X, Y = marks[k].T
        for label, R in [("summary", t[k][1]), ("profile", scale[k])]:
            z = np.log10(f[k]*R)
            dx = X-402.5-sx*z
            v = p[k][:, 3]
            if label == "summary":
                assert max(abs(dx)) <= Q
            A = design(np.r_[XLOG, z])
            err, fit, weights = minimax(A, np.r_[marks["xt"], X])
            tests.append(dict(case=k, field="x_"+label, n=len(X), outside=sum(abs(dx) > Q),
                              max_error=max(abs(dx)), rms=np.sqrt(np.mean(dx*dx)), best=err,
                              intercept=fit[0], slope=fit[1]))
            for j in np.flatnonzero(abs(weights) > 1e-9):
                witnesses.append(dict(case=k, field="x_"+label, index=int(j+1),
                                      predictor=A[j, 1], coordinate=np.r_[marks["xt"], X][j],
                                      weight=weights[j]))
        for label, v in [("profile", p[k][:, 3]),
                         ("rescaled", p[k][:, 3]*(scale[k]/t[k][1])**2)]:
            dy = Y[:-1]-329-sy*v
            A = design(np.r_[YVAL, v])
            obs = np.r_[marks["yt"], Y[:-1]]
            err, fit, weights = minimax(A, obs)
            tests.append(dict(case=k, field="y_"+label, n=len(v), outside=sum(abs(dy) > Q),
                              max_error=max(abs(dy)), rms=np.sqrt(np.mean(dy*dy)), best=err,
                              intercept=fit[0], slope=fit[1]))
            for j in np.flatnonzero(abs(weights) > 1e-9):
                witnesses.append(dict(case=k, field="y_"+label, index=int(j+1),
                                      predictor=A[j, 1], coordinate=obs[j], weight=weights[j]))
        # Wrong alignment: treat last PDF mark as last archived cell.
        bad = Y[1:]-329-sy*p[k][:, 3]
        controls.append(dict(case=k, n=len(bad), shifted_max=max(abs(bad)),
                             shifted_outside=sum(abs(bad) > Q), final_y=t[k][1]*f[k][-1],
                             last_mark_X=X[-1], last_mark_Y=Y[-1]))
        for tol in (.25, .30, .50):
            for groups in (k, CASES):
                L, H = coordinate_bounds(marks, f, k, groups, tol)
                bounds.append(dict(case=k, calibration=groups, tolerance=tol, low=L, high=H,
                                   summary=t[k][1], profile=scale[k],
                                   contains_summary=int(L <= t[k][1] <= H),
                                   contains_profile=int(L <= scale[k] <= H)))
                if groups == CASES and tol == Q:
                    print(k, L, H, t[k][1], scale[k])
    write(out/"agreement.csv", tests)
    write(out/"axis_bounds.csv", bounds)
    write(out/"shift.csv", controls)
    write(out/"dual.csv", witnesses)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
