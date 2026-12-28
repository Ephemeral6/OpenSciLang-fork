#!/usr/bin/env python3
"""Two anharmonicity checks for one relaxed MB-pol minimum (output of vib.py).

  anharm.py stretch MIN.xyz              local O-H stretch: 1D scan of each H along its O-H bond (O and all other atoms fixed),
                                         1D Schroedinger equation; prints the anharmonic minus harmonic zero-point energy per bond
  anharm.py md MIN.xyz T PS SEED [EQ]    classical Langevin MD (BAOAB, dt 0.5 fs, friction 5/ps) started at the minimum;
                                         prints <U> - E0 - (3N-6)RT/2 (the classical anharmonic excess energy) with block errors

Prints one JSON line. md also writes frames at 2, 4, 6 ps of sampling and the last frame (MIN-mdT-sSEED-f1..3/end.xyz) for quenching. Energies kJ/mol, lengths A, masses u, time ps.
Needs MBX_LIB, numpy, scipy; PYTHONPATH must contain problems/ice/tools and this directory.
"""
import json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.interpolate import CubicSpline
import water, mbpol
from vib import MASS_H2O

R = 0.00831446262
HBAR2 = 0.403329    # hbar^2 / (u A^2) in kJ/mol
SCAN = np.array([-0.30, -0.22, -0.15, -0.10, -0.05, 0.0, 0.05, 0.10, 0.15, 0.22, 0.30, 0.40, 0.52])


def level0(d, v, mass):
    """Ground level of -hbar^2/(2m) psi'' + V psi on a fine grid (finite differences), V from a cubic spline through (d, v)."""
    x = np.linspace(d[0], d[-1], 1201)
    h = x[1] - x[0]
    vv = CubicSpline(d, v)(x)
    k = HBAR2 / (2 * mass * h * h)
    return eigh_tridiagonal(vv + 2 * k, -k * np.ones(len(x) - 1), select="i", select_range=(0, 0))[0][0]


def main():
    do, path = sys.argv[1:3]
    _, mols = next(water.read(path))
    s = mbpol.System(mols)
    x0 = np.array(mbpol.flat(mols))
    e0 = s.gradient(x0.tolist())[0]
    t0 = time.time()
    res = {"file": Path(path).stem, "E0": e0}
    if do == "stretch":
        mh = MASS_H2O[1]
        per = []
        for i in range(len(mols)):
            for a in (1, 2):
                o, hi = 9 * i, 9 * i + 3 * a
                u = x0[hi:hi + 3] - x0[o:o + 3]
                r0 = np.linalg.norm(u)
                u /= r0
                v = []
                for dd in SCAN:
                    x = x0.copy()
                    x[hi:hi + 3] += dd * u
                    v.append(s.gradient(x.tolist())[0] - e0)
                v = np.array(v)
                c = np.polyfit(SCAN[3:8], v[3:8], 4)          # curvature at the minimum from the 5 central points
                kk = 2 * c[2]
                w_h = math.sqrt(kk / mh)                      # sqrt(kJ/mol/(A^2 u)) = 1e13 rad/s
                zpe_h = 0.5 * math.sqrt(HBAR2) * w_h
                zpe_a = level0(SCAN, v, mh)
                bonded = any(j != i and np.linalg.norm(x0[9 * j:9 * j + 3] - x0[hi:hi + 3]) < 2.5 for j in range(len(mols)))
                per.append({"mol": i, "h": a, "r0": r0, "w_cm": w_h * 1e13 / (2 * math.pi * 2.99792458e10), "zpe_h": zpe_h, "zpe_a": zpe_a, "bonded": bonded})
        d = np.array([p["zpe_a"] - p["zpe_h"] for p in per])
        b = np.array([p["bonded"] for p in per])
        res.update({"sum_anh_minus_harm": float(d.sum()), "n_oh": len(per), "n_bonded": int(b.sum()),
                    "mean_bonded": float(d[b].mean()) if b.any() else None, "mean_free": float(d[~b].mean()) if (~b).any() else None,
                    "sum_zpe_h": float(sum(p["zpe_h"] for p in per)), "per_bond": per})
    elif do == "md":
        T, ps, seed = float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
        eq = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
        rng = np.random.default_rng(seed)
        m = np.tile(np.repeat(MASS_H2O, 3), len(x0) // 9)
        kt, dt, gamma = R * T, 0.0005, 5.0
        nint = len(x0) - 6
        x = x0.copy()
        v = rng.normal(size=len(x)) * np.sqrt(100 * kt / m)
        v = (v.reshape(-1, 3) - (v.reshape(-1, 3) * m[::3, None]).sum(0) / m[::3].sum()).ravel()
        e, g = s.gradient(x.tolist())
        g = np.array(g)
        c1 = math.exp(-gamma * dt)
        c2 = np.sqrt((1 - c1 * c1) * 100 * kt / m)
        nsteps, neq = int(round(ps / dt)), int(round(eq / dt))
        u, kin, hb = [], [], []
        for k in range(neq + nsteps):
            v -= 0.5 * dt * 100 * g / m
            x += 0.5 * dt * v
            v = c1 * v + c2 * rng.normal(size=len(x))
            x += 0.5 * dt * v
            e, g = s.gradient(x.tolist())
            g = np.array(g)
            v -= 0.5 * dt * 100 * g / m
            if k >= neq and (k - neq) % 2 == 0:
                u.append(e - e0)
                kin.append(float((m * v * v).sum() / 200))
            if k >= neq and (k - neq) % 2000 == 0:
                frame = [[x[9 * i + 3 * j:9 * i + 3 * j + 3].tolist() for j in range(3)] for i in range(len(mols))]
                hb.append(len(water.bonds(frame)))
                if (k - neq) % 4000 == 0 and k > neq:   # frames at 2, 4, 6 ps of sampling, for quenching
                    water.write(str(Path(path).with_suffix("")) + f"-md{int(T)}-s{seed}-f{(k - neq) // 4000}.xyz", frame, f"model=mb-pol n={len(frame)} MD frame T={T} seed={seed}")
        new = [[x[9 * i + 3 * j:9 * i + 3 * j + 3].tolist() for j in range(3)] for i in range(len(mols))]
        water.write(str(Path(path).with_suffix("")) + f"-md{int(T)}-s{seed}-end.xyz", new, f"model=mb-pol n={len(new)} last MD frame T={T} seed={seed}")
        u = np.array(u)
        blocks = np.array_split(u, 20)
        bm = np.array([b.mean() for b in blocks])
        res.update({"T": T, "ps": ps, "eq_ps": eq, "seed": seed, "mean_U": float(u.mean()), "excess": float(u.mean() - nint * kt / 2),
                    "excess_err": float(bm.std(ddof=1) / math.sqrt(len(bm))), "block_means": bm.tolist(),
                    "kin_T": float(np.mean(kin) * 2 / len(x) / R), "hb": hb})
    s.close()
    res["t_s"] = time.time() - t0
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
