"""Bound the three-point quadratic peak, including calibration and rounding."""
import itertools
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from calibrate import CASES, XLOG, YVAL, inputs, minimax, write


def inverse(coords, values, tol, obj):
    # values = a * (coordinates before rounding) + b, a > 0
    M = np.c_[coords, np.ones_like(coords)]
    A = np.vstack([M, -M])
    A[:, 0] -= tol
    result = []
    for sign in (1., -1.):
        fit = linprog(sign*np.asarray(obj), A_ub=A, b_ub=np.r_[values, -values],
                      bounds=[(1e-9, None), (None, None)],
                      options={"primal_feasibility_tolerance": 1e-10})
        assert fit.success
        result.append(sign*fit.fun)
    return result


def shape(r, vals):
    """Vertex relative to center for nodes -r, 0, 1."""
    d, e = vals[1]-vals[0], vals[1]-vals[2]
    assert min(d, e, r) > 0
    step = (d-e*r*r)/(2*(d+e*r))
    height = vals[1]+(d-e*r*r)**2/(4*r*(1+r)*(d+e*r))
    return step, height


def peak(x, y):
    i = np.argmax(y)
    L, H = x[i]-x[i-1], x[i+1]-x[i]
    step, value = shape(L/H, y[i-1:i+2])
    return value, x[i]+step*H


def ratio_bounds(X, marks, tol):
    lo, hi = np.log(10.)*np.array(inverse(marks["xt"], XLOG, tol, [1., 0.]))
    left, right = np.diff(X)
    assert min(left, right) > 2*tol
    a = -np.expm1(-lo*(left-2*tol))/np.expm1(hi*(right+2*tol))
    b = -np.expm1(-hi*(left+2*tol))/np.expm1(lo*(right-2*tol))
    return a, b


def ordinate_bounds(Y, tol, r1, r2):
    # All tested vertices fall to the right of the central point. On the
    # right the three Lagrange weights have signs -, +, +. Height decreases
    # with r for a positive step, by the expression in shape().
    assert Y[1]-Y[0]-2*tol > (Y[1]-Y[2]+2*tol)*r2**2
    signs = np.array([-1, 1, 1])
    low = shape(r2, Y-tol*signs)[1]
    high = shape(r1, Y+tol*signs)[1]
    check = []
    for r, v in itertools.product((r1, r2), itertools.product([-tol, tol], repeat=3)):
        triple = Y+v
        root, h = shape(r, triple)
        a, b, c = np.linalg.solve(np.vander([-r, 0., 1.], 3), triple)
        assert 0 < root < 1 and a < 0 and abs(h-(c-b*b/(4*a))) < 1e-9
        check.append(h)
    assert low == min(check) and high == max(check)
    return low, high


def possible(x, y, loc, height, marks):
    # Test both peak coordinates jointly. Unknown chart offset, slope
    # and nonnegative magnitude of quadratic curvature in PDF coordinates.
    M = np.c_[np.ones(11), np.r_[YVAL, [height]*3], np.r_[np.zeros(8), -(x-loc)**2]]
    best, params, dual = minimax(M, np.r_[marks["yt"], y])
    return dict(error=best, intercept=params[0], slope=params[1], curvature=params[2],
                active_dual=int(sum(abs(dual) > 1e-8)))


def controls():
    # Synthetic nonuniform grid. One polynomial gives all heights exactly.
    x = np.array([11., 14., 18.])
    y = 9.-.05*(x-15.)**2
    h, p = peak(x, y)
    assert abs(h-9) < 1e-12 and abs(p-15) < 1e-12
    assert abs(peak(3*x, y)[0]-h) < 1e-12
    fake = {"yt": 329+YVAL*1328.5/14}
    pts = 329+y*1328.5/14
    assert possible(x, pts, p, h, fake)["error"] < 1e-8
    assert possible(x, pts, p, h+.1, fake)["error"] > .25


def main(prior, dns, scratch, out):
    controls()
    z, table, p, f, scale = inputs(prior, dns, scratch)
    rows, paired, details = [], [], []
    for k in CASES:
        X, Y = z[k].T
        j = int(Y.argmax())
        loc = slice(j-1, j+2)
        R, H, P = table[k][[1, 5, 6]]
        U = f[k]*R
        assert np.all((U[loc] >= 5) & (U[loc] <= 40))
        assert np.argmax(p[k][:, 3]) == j
        assert Y[j]-max(np.delete(Y, j)) > 1.
        x, y = U[loc], Y[loc]
        L, A = peak(p[k][:, 0], p[k][:, 3])
        for name, nodes, h, pt in [
            ("summary", x, H, P), ("profile", p[k][loc, 0], L, A),
            ("renormalized", x, L*(scale[k]/R)**2, A*R/scale[k])]:
            assert nodes[0] < pt < nodes[-1]
            fit = possible(nodes, y, pt, h, z)
            # At the nominal calibration, each point gives a curvature interval.
            distance = (nodes-pt)**2
            low = max((h-(y+.25-329)*14/1328.5)/distance)
            high = min((h-(y-.25-329)*14/1328.5)/distance)
            paired.append(dict(case=k, source=name, height=h, position=pt,
                               fixed_low=low, fixed_high=high, **fit))
        r = (x[1]-x[0])/(x[2]-x[1])
        for idx in range(j-1, j+2):
            details.append(dict(case=k, offset=idx-j, y_grid=U[idx],
                                y_profile=p[k][idx, 0], drawn=(Y[idx]-329)*14/1328.5,
                                at_profile=p[k][idx, 3], tick_units=Y[idx]))
        for tol in (.25, .30, .50):
            l, u = ratio_bounds(X[loc], z, tol)
            assert l <= r <= u
            for mode, lo, hi in [("grid", r, r), ("markers", l, u)]:
                a, b = ordinate_bounds(y, tol, lo, hi)
                lower = inverse(z["yt"], YVAL, tol, [a, 1])[0]
                upper = inverse(z["yt"], YVAL, tol, [b, 1])[1]
                rows.append(dict(case=k, tolerance=tol, spacing=mode, ratio_min=lo, ratio_max=hi,
                                 fixed_low=(a-329)*14/1328.5, fixed_high=(b-329)*14/1328.5,
                                 free_low=lower, free_high=upper, table=H, profile=L,
                                 table_ok=int(lower <= H <= upper), profile_ok=int(lower <= L <= upper)))
        print(k, *[(v["source"], round(v["error"], 5)) for v in paired[-3:]],
              [round(rows[-5][f], 7) for f in ("free_low", "free_high")])
    write(out/"triple.csv", details)
    write(out/"paired.csv", paired)
    write(out/"height.csv", rows)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
