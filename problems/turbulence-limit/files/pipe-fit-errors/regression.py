"""Reconstruct uncertainty ranges from the Fig. 6 markers and fitted lines.
All calculations conditional on six equally weighted design points and alpha=.18.
"""
from itertools import product, combinations
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog, lsq_linear

from arithmetic import DATA, box, write

PRINTED = np.array([495.6, 1132.2, 1972., 3026.8, 6006.4, 12054.5])
STEP = 12/1328.5
CENTER = 329.


def limits(s):
    return np.array(list(map(float, box(s))))


def fit_design(Re):
    x = Re**(-.18)
    D = np.column_stack([np.ones(6), -x])
    M = np.linalg.pinv(D)
    H = np.eye(6)-D @ M
    rms = np.sqrt(np.mean(x**2))
    unit = 1/np.sqrt(4*np.sum((x-x.mean())**2))
    assert np.max(abs(H @ D)) < 1e-12
    assert max(abs(np.sqrt(np.diag(np.linalg.inv(D.T @ D))/4)-unit*np.array([rms, 1.]))) < 1e-12
    return D, M, H, rms, unit


def line_points(chart, panel, i):
    pts = chart["line"+str(i)]
    j = np.rint((pts[:, 0]-402.5)*99/2214.5)
    ok = abs(pts[:, 0]-402.5-j*2214.5/99) <= .250001
    assert np.all((pts[~ok, 1] == 329)) and np.all(np.diff(j[ok]) > 0)
    if panel == "a":
        x = (250.*400.**(j/99))**(-.18)
        predicted = 402.5+2214.5*np.log(np.array([1000, 10000, 100000])/250)/np.log(400.)
    else:
        x = .126+.244*j/99
        predicted = 402.5+2214.5*(np.arange(.15, .36, .05)-.126)/.244
    assert np.max(abs(chart["ticks"]-predicted)) < .251
    return x[ok], (pts[ok, 1]-CENTER)*STEP, int(sum(~ok))


def strips(x, y, delta=.25):
    # Intersection of |A-B*x_j-y_j| <= delta*STEP.
    # A lower bound from one point cannot exceed an upper bound from another.
    dx = x[None, :]-x[:, None]
    dy = y[:, None]-y[None, :]
    good = dx > 1e-12
    lo = np.max((dy[good]-2*delta*STEP)/dx[good])
    hi = np.min((dy[good]+2*delta*STEP)/dx[good])
    # Recover min and max A at min and max B because all x are positive.
    return np.array([lo, hi, max(y+lo*x)-delta*STEP, min(y+hi*x)+delta*STEP])


def symbol_box(Y, D, M, H, rms, factor, tol):
    # Work with a single anchor point per marker, not assuming the origin
    # of different marker shapes. Constant offsets cancel for slope and SSE.
    z = (Y-Y.mean())*STEP
    width = STEP*tol
    center = M[1] @ z
    spread = np.sum(abs(M[1]))*width
    vertices = np.array(list(product([-width, width], repeat=6)))
    top = max(np.linalg.norm((vertices+z) @ H, axis=1))
    # Lower bound by a separating unit vector on the residual subspace.
    # Any unit u gives ||H(z+d)|| >= u.Hz - width*||H.T u||_1.
    fit = lsq_linear(H, -(H @ z), bounds=(-width, width), tol=1e-14)
    r = H @ (z+fit.x)
    norm = np.linalg.norm(r)
    bottom = 0.
    if norm > 1e-10:
        u = r/norm
        bottom = max(0., u @ (H @ z) - width*np.linalg.norm(H.T @ u, 1))
    assert norm-bottom < 2e-6
    return dict(B_center=center, B_low=center-spread, B_high=center+spread,
                se_B_min=bottom*factor, se_B_max=top*factor,
                se_A_min=bottom*factor*rms, se_A_max=top*factor*rms,
                min_gap=(norm-bottom)*factor, center_se_B=factor*np.linalg.norm(H @ z))


def region(row, x, y, rms, tol=.25, extra=True):
    # Variables are A, B and s=SE(B). All rounding constraints here are linear.
    A, seA, rA, B, seB, rB = map(limits, row[1:])
    L, U = max(seA[0]/rms, seB[0]), min(seA[1]/rms, seB[1])
    upper = [np.c_[np.ones(len(x)), -x, np.zeros(len(x))]]
    rhs = [y+tol*STEP]
    upper.append(-upper[0])
    rhs.append(-y+tol*STEP)
    upper.append(np.array([[-rA[1], 0, 100*rms], [rA[0], 0, -100*rms]]))
    rhs.append(np.zeros(2))
    if extra:
        upper.append(np.array([[0, -rB[1], 100], [0, rB[0], -100]]))
        rhs.append(np.zeros(2))
    bounds = [A, B, (L, U)]
    mat, h = np.vstack(upper), np.concatenate(rhs)
    def solve(obj):
        return linprog(obj, A_ub=mat, b_ub=h, bounds=bounds,
                       options={"primal_feasibility_tolerance": 1e-9})
    # Average extremal points for an interior candidate.
    answers = [solve(c) for c in np.r_[np.eye(3), -np.eye(3)]]
    if not all(v.success for v in answers):
        assert all(v.status == 2 for v in answers)
        return None
    pts = np.array([s.x for s in answers])
    assert np.max(mat @ pts.T-h[:, None]) < 1e-8
    return pts.mean(axis=0), pts.min(axis=0), pts.max(axis=0)


def residual_witness(D, M, H, factor, abc, Y, tol, diamond):
    """Interpolation between two feasible residuals, at fixed A,B.
    Four free coordinates after fitting intercept and slope. Box section
    vertices come from fixing four entries at endpoints and solving for two.
    """
    A, B, s = abc
    fit = D @ [A, B]
    h = s/factor
    if diamond:
        origin = np.rint(2*(Y-20.477))/2
        z = (origin-CENTER)*STEP
    else:
        # Only the vertical separations are used.
        z = (Y-Y.mean())*STEP+fit.mean()
    t = tol*STEP
    offsets = []
    for fixed in combinations(range(6), 4):
        free = sorted(set(range(6))-set(fixed))
        block = np.zeros((6, 16))
        block[list(fixed)] = np.array(list(product([-t, t], repeat=4))).T
        b = D.T @ ((fit-z)[:, None]-block)
        block[free] = np.linalg.solve(D[free, :].T, b)
        for r in block.T:
            if np.max(abs(r)) <= t+1e-11:
                offsets.append(r)
    if not offsets:
        return None
    rv = np.array(offsets)+z-fit
    norm = np.linalg.norm(rv, axis=1)
    hi = rv[norm.argmax()]
    # To construct a low-norm witness, descend on the convex hull using
    # the exact minimum along a segment to the best vertex.
    lo = rv[norm.argmin()].copy()
    for _ in range(500):
        end = rv[np.argmin(rv @ lo)]
        delta = end-lo
        if delta @ delta < 1e-28:
            break
        step = np.clip(-(lo @ delta)/(delta @ delta), 0, 1)
        lo += step*delta
        if np.linalg.norm(lo) < h:
            break
    if np.linalg.norm(lo) > h or np.linalg.norm(hi) < h:
        return None
    for _ in range(65):
        mid = (lo+hi)/2
        if np.linalg.norm(mid) < h:
            lo = mid
        else:
            hi = mid
    result = fit+hi
    assert max(abs(result-z)) <= t+2e-11
    assert max(abs(M @ result-abc[:2])) < 1e-10
    assert abs(np.linalg.norm(H @ result)*factor-s) < 1e-10
    return result, (result-z)/STEP


def main(local, prior, out):
    a, b = [np.load(local/(side+".npz")) for side in ("a", "b")]
    import csv
    with (prior/"scale.csv").open() as f:
        scales = {r["case"]: r for r in csv.DictReader(f) if r["family"] == "profile"}
    cases = "BCDEFG"
    re_sets = {"table1": PRINTED, "summary": np.array([float(scales[k]["Re_global"]) for k in cases]),
               "grid": np.array([float(scales[k]["inferred"]) for k in cases])}
    lines, errors, compatible, witnesses, propagation = [], [], [], [], []
    for j, row in enumerate(DATA):
        ya, yb = a["mark"+str(j)][:, 1], b["mark"+str(j)][:, 1]
        assert np.array_equal(ya, yb)
        xa, va, clip_a = line_points(a, "a", j)
        xb, vb, clip_b = line_points(b, "b", j)
        x, y = np.r_[xa, xb], np.r_[va, vb]
        for lab, u, v, n in [("a", xa, va, clip_a), ("b", xb, vb, clip_b),
                             ("both", x, y, clip_a+clip_b)]:
            L, U, low_a, high_a = strips(u, v)
            lines.append(dict(y=row[0], panel=lab, n=len(u), clipped=n,
                              A_low=low_a, A_high=high_a, B_low=L, B_high=U,
                              intersects=int(L <= U)))
        for design, Re in re_sets.items():
            D, M, H, rms, f = fit_design(Re)
            p = symbol_box(ya, D, M, H, rms, f, .26)
            errors.append(dict(y=row[0], design=design, rms=rms, **p))
            all_ok = region(row, x, y, rms)
            partial = region(row, x, y, rms, extra=(row[0] != "200"))
            status = dict(y=row[0], design=design, all_fields=int(all_ok is not None),
                          except_200_percent=int(partial is not None))
            found = None
            if partial is not None:
                abc = partial[0]
                for tol in (.25, .26, .30, .50):
                    found = residual_witness(D, M, H, f, abc, ya, tol, row[0] == "200")
                    if found is not None:
                        vals, delta = found
                        for k, R, z, shift in zip(cases, Re, vals, delta):
                            witnesses.append(dict(y=row[0], design=design, case=k, Re_tau=R,
                                                  tol=tol, candidate=z, adjustment=shift))
                        break
            status["witness_tol"] = tol if found is not None else ""
            if partial is not None:
                A, B, se = partial[0]
                status.update(A=A, B=B, se_A=rms*se, se_B=se,
                              percent_A=100*rms*se/A, percent_B=100*se/B)
            else:
                status.update(A="", B="", se_A="", se_B="", percent_A="", percent_B="")
            compatible.append(status)
            if design == "table1":
                print(row[0], L, U, p["se_B_min"], p["se_B_max"], status)
                # Illustrative OLS propagation from displayed central values.
                xbar = np.mean(-D[:, 1])
                se = float(row[5])
                for R in (12054.5, 20000., 100000., 1000000.):
                    q = R**(-.18)
                    corr = xbar/rms
                    joint = se*np.sqrt((q-xbar)**2+np.var(D[:, 1]))
                    direct = se*np.linalg.norm(np.array([1., -q]) @ M)/(2*f)
                    assert abs(direct-joint) < 1e-10
                    propagation.append(dict(y=row[0], Re_tau=R, rho=corr,
                                            se_joint=joint, se_independent=se*np.hypot(rms, q),
                                            se_gain_from_G=se*abs(12054.5**(-.18)-q)))
    write(out/"lines.csv", lines)
    write(out/"marker_bounds.csv", errors)
    write(out/"feasible.csv", compatible)
    if witnesses:
        write(out/"examples.csv", witnesses)
    write(out/"propagation.csv", propagation)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
