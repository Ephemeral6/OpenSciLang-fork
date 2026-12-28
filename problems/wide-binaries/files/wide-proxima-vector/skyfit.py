"""Recover the seven state coordinates from Fig. 1 alone. No input from
Fig. C.1 or the orbit elements table. The center and physical scale use Table 2.
"""
import itertools
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from space import B1, GM, K, TIMES, observed, propagate, record, sky, write


def integrate(p):
    # State transition derivatives for all six initial values and the mass.
    def derivative(t, z):
        r, v = z[:3], z[3:6]
        D = z[6:].reshape(6, 7)
        g = GM/np.linalg.norm(r)**3
        force = -p[6]*g
        jac = force*(D[:3] - (3/(r @ r))*r[:, None]*(r @ D[:3]))
        jac[:, 6] -= g*r
        return np.concatenate([v, force*r, D[3:].ravel(), jac.ravel()])
    init = np.eye(6, 7)
    init[3:] /= K
    z0 = np.r_[p[:3], p[3:6]/K, init.ravel()]
    sol = solve_ivp(derivative, [0., TIMES[-1]], z0, method="DOP853",
                    t_eval=TIMES, rtol=1e-11, atol=1e-13)
    assert sol.success
    x = sol.y[:3].T
    y, dy = sky(x, jac=True)
    return y, dy @ sol.y[6:].T.reshape(len(x), 6, 7)[:, :3]


def solve(obs, p0, fixed_sign=False, held=False):
    # Keep the present star near the measured line of sight but do not use
    # observed velocities in the objective. Broad box in kau, km/s, solar mass.
    low = [-16., -4., -9., -.4, 0. if fixed_sign else -.4, -.4, 1.6]
    high = [-8., 3., -2., .4, .4, .4, 2.8]
    mask = (np.arange(len(TIMES)) % 2 == 0) if held else np.ones(len(TIMES), bool)
    def err(p):
        if not np.array_equal(p, err.at):
            y, j = integrate(p)
            err.at = p.copy()
            err.v = (y-obs)[mask].ravel(), j[mask].reshape(-1, 7)
        return err.v
    err.at = None
    sol = least_squares(lambda p: err(p)[0], p0, jac=lambda p: err(p)[1],
                        bounds=(low, high), x_scale="jac", max_nfev=120,
                        ftol=3e-12, gtol=3e-12, xtol=3e-12)
    y = integrate(sol.x)[0]
    # Avoid using closed-form elements when the optimizer left the bound family.
    bound = np.linalg.norm(sol.x[:3])*np.sum((sol.x[3:6]/K)**2) < 2*GM*sol.x[6]
    if bound:
        discrepancy = np.max(abs(sky(propagate(sol.x)[0])-y))
        assert discrepancy < 1e-6
    else:
        discrepancy = ""
    return sol, dict(held=held, nonnegative_V=fixed_sign, nfit=sum(mask),
                     ntest=sum(~mask), success=sol.success, nfev=sol.nfev,
                     active=" ".join(map(str, sol.active_mask)), rank=np.linalg.matrix_rank(sol.jac),
                     bound=bool(bound), integration_check_deg=discrepancy,
                     rms_fit=np.sqrt(np.mean((y-obs)[mask]**2)),
                     rms_test=np.sqrt(np.mean((y-obs)[~mask]**2)) if held else "",
                     max_deg=np.max(abs(y-obs)), **{f"p{k}": v for k, v in enumerate(sol.x)})


def main(scratch, out):
    obs = np.load(scratch/"plots.npz")["sky"]
    results, fits = [], []
    # All eight choices of initial velocity signs. Include constrained
    # nonnegative V controls and held-out epochs for the Table 2 starts.
    starts = []
    for j, s in enumerate(itertools.product((1., -1.), repeat=3)):
        p = B1.copy()
        p[3:6] *= s
        starts.append(("B1_"+str(j), p, False, False))
    for fixed, held in itertools.product((False, True), repeat=2):
        starts.append(("T2", observed(), fixed, held))
        p = observed()
        p[4] = .01 if fixed else -.01
        starts.append(("near_zero", p, fixed, held))
    for label, p0, fixed, held in starts:
        fit, stats = solve(obs, p0, fixed, held)
        results.append(dict(start=label, **stats))
        fits.append(fit)
        print(label, fixed, held, fit.success, fit.nfev,
              stats["rms_fit"], stats["rms_test"], fit.x[4], flush=True)
    write(out/"sky_fits.csv", results)
    best = []
    for fixed, held in itertools.product((False, True), repeat=2):
        idx = min((i for i, a in enumerate(results) if (a["nonnegative_V"], a["held"]) == (fixed, held)),
                  key=lambda k: results[k]["rms_fit"])
        p = fits[idx].x
        best.append(record("fit_"+str(int(fixed))+"_"+str(int(held)), p))
        if not (fixed or held):
            np.save(scratch/"fit.npy", p)
    write(out/"best_fits.csv", best)
    # Compare the variational Jacobian with symmetric finite differences.
    p = np.load(scratch/"fit.npy")
    D = integrate(p)[1]
    checks = []
    for i, step in enumerate([1e-5]*3+[1e-7]*3+[1e-6]):
        dp = np.eye(7)[i]*step
        J = (sky(propagate(p+dp)[0])-sky(propagate(p-dp)[0]))/(2*step)
        diff = np.max(abs(D[:, :, i]-J))
        assert diff < 2e-5
        checks.append(dict(index=i, step=step, max_abs_error=diff))
    write(out/"jacobian.csv", checks)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
