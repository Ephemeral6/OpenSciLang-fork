#!/usr/bin/env python3
"""Harmonic vibrations of a water cluster in MB-pol (flexible molecules), via MBX and the topic's mbpol.py.

  vib.py IN.xyz OUTDIR [--step 0.005] [--tol 1e-3] [--norelax]

1. Relax tightly (scipy L-BFGS-B on Cartesian coordinates, largest gradient component < tol kJ/mol/A).
2. Hessian by central differences of the analytic MBX gradient (step in A), mass-weighted.
3. Project out overall translation and rotation, diagonalise. Masses for H2O and for D2O (same Hessian).
Writes OUTDIR/NAME.xyz (relaxed), OUTDIR/NAME.freq (wavenumbers in 1/cm, H2O and D2O columns)
and OUTDIR/NAME.json (energy, force, principal moments of inertia, timing).
Needs MBX_LIB, numpy, scipy; PYTHONPATH must contain problems/ice/tools.
"""
import argparse, json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
import water, mbpol

MASS_H2O = (15.9949146, 1.00782503, 1.00782503)
MASS_D2O = (15.9949146, 2.01410178, 2.01410178)
TO_CM = 1e13 / (2 * math.pi * 2.99792458e10)  # sqrt(kJ/mol / (A^2 u)) = 1e13 rad/s


def frequencies(h, x, masses):
    m = np.tile(np.repeat(masses, 3), len(x) // 9)
    s = np.sqrt(m)
    hw = h / np.outer(s, s)
    p = x.reshape(-1, 3)
    w = m[::3]
    p = p - (p * w[:, None]).sum(0) / w.sum()
    fixed = [np.outer(np.sqrt(w), a).ravel() for a in np.eye(3)] + [(np.cross(a, p) * np.sqrt(w)[:, None]).ravel() for a in np.eye(3)]
    q = np.linalg.qr(np.array(fixed).T)[0]
    keep = np.eye(len(x)) - q @ q.T
    ev = np.linalg.eigvalsh(keep @ hw @ keep)
    ev = np.delete(ev, np.argsort(abs(ev))[:6])
    return np.sign(ev) * np.sqrt(abs(ev)) * TO_CM


def inertia(x, masses):
    m = np.tile(masses, len(x) // 9)
    p = x.reshape(-1, 3)
    p = p - (p * m[:, None]).sum(0) / m.sum()
    t = (m[:, None, None] * ((p * p).sum(1)[:, None, None] * np.eye(3) - p[:, :, None] * p[:, None, :])).sum(0)
    return sorted(np.linalg.eigvalsh(t).tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file")
    ap.add_argument("out")
    ap.add_argument("--step", type=float, default=0.005)
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--norelax", action="store_true")
    a = ap.parse_args()
    name = Path(a.file).stem
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    _, mols = next(water.read(a.file))
    system = mbpol.System(mols)
    x0 = np.array(mbpol.flat(mols))
    calls = [0]

    def fg(x):
        calls[0] += 1
        e, g = system.gradient(x.tolist())
        return e, np.array(g)

    t0 = time.time()
    e0, g0 = fg(x0)
    x, info = x0, "not relaxed"
    if not a.norelax:
        for _ in range(5):
            r = minimize(fg, x, jac=True, method="L-BFGS-B", options={"maxiter": 20000, "maxcor": 30, "ftol": 1e-15, "gtol": a.tol})
            x = r.x
            if abs(r.jac).max() < a.tol:
                break
        info = r.message if isinstance(r.message, str) else r.message.decode()
    e, g = fg(x)
    t1 = time.time()
    rows = []
    for i in range(len(x)):
        xp, xm = x.copy(), x.copy()
        xp[i] += a.step
        xm[i] -= a.step
        rows.append((fg(xp)[1] - fg(xm)[1]) / (2 * a.step))
    h = np.array(rows)
    asym = float(abs(h - h.T).max())
    h = (h + h.T) / 2
    t2 = time.time()
    system.close()
    fh, fd = frequencies(h, x, MASS_H2O), frequencies(h, x, MASS_D2O)
    new = [[x[9 * i + 3 * k:9 * i + 3 * k + 3].tolist() for k in range(3)] for i in range(len(mols))]
    kind, core = water.ice(new)
    shift = float(np.abs(x - x0).max())
    water.write(out / f"{name}.xyz", new, f"model=mb-pol n={len(new)} E={e:.4f} kJ/mol")
    np.savetxt(out / f"{name}.freq", np.column_stack([fh, fd]), fmt="%.3f", header="wavenumber/cm-1 H2O  D2O")
    res = {"file": name, "n": len(new), "E_in": e0, "E": e, "force_in": float(abs(g0).max()), "force": float(abs(g).max()), "largest_shift_A": shift,
           "relax": info, "core": len(core), "bonds": len(water.bonds(new)), "imag_H2O": int((fh < 0).sum()), "lowest_H2O": fh[:4].tolist(),
           "highest_H2O": float(fh.max()), "inertia_H2O": inertia(x, MASS_H2O), "inertia_D2O": inertia(x, MASS_D2O), "hessian_asym": asym,
           "step": a.step, "calls": calls[0], "t_relax_s": t1 - t0, "t_hessian_s": t2 - t1}
    (out / f"{name}.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
