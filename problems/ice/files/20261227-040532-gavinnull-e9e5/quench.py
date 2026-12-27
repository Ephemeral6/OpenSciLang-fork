"""Quench Monte Carlo snapshots to the nearest minimum and report energy, hydrogen bonds and ice core.
usage: python quench.py WATER_PY MODEL E0 SNAP.xyz...   (WATER_PY = path of problems/ice/tools/water.py)
Uses the energy, L-BFGS (descend), rigid shape and CHILL+ of water.py; only the energy gradient is re-implemented
with numpy for speed and is checked against water.py on the first structure."""
import importlib.util, os, sys
import numpy as np

spec = importlib.util.spec_from_file_location("water", sys.argv[1])
water = importlib.util.module_from_spec(spec)
spec.loader.exec_module(water)
model, E0 = sys.argv[2], float(sys.argv[3])
q, d, a12, c6 = water.MODELS[model]
chg = np.array([q, q, -2 * q])


def grad(mols):
    m = np.array(mols)                                   # (N, 3, 3): O, H1, H2
    o = m[:, 0]
    z = m[:, 1] + m[:, 2] - 2 * o
    z /= np.linalg.norm(z, axis=1)[:, None]
    s = np.stack([m[:, 1], m[:, 2], o + d * z], axis=1)  # charge sites (N, 3, 3)
    n = len(m)
    dO = o[:, None] - o[None]
    r2 = (dO ** 2).sum(-1) + np.eye(n)
    r6 = 1 / r2 ** 3
    iu = ~np.eye(n, dtype=bool)
    e = 0.5 * ((a12 * r6 * r6 - c6 * r6) * iu).sum()
    gl = ((12 * a12 * r6 * r6 - 6 * c6 * r6) / r2 * iu)[..., None] * dO
    fO = gl.sum(1)
    ds = s[:, None, :, None, :] - s[None, :, None, :, :]  # (N, N, 3, 3, 3)
    rr = np.sqrt((ds ** 2).sum(-1))
    rr[np.arange(n), np.arange(n)] = 1.0
    qq = water.COULOMB * chg[:, None] * chg[None, :]
    ec = qq[None, None] / rr
    ec[np.arange(n), np.arange(n)] = 0.0
    e += 0.5 * ec.sum()
    fs = ((ec / rr ** 2)[..., None] * ds).sum(axis=(1, 3))  # force on each site (N, 3, 3)
    ftot = fO + fs.sum(1)
    torque = np.cross(s - o[:, None], fs).sum(1)
    g = np.concatenate([-ftot, -torque], axis=1).ravel()
    return e, list(g)


def main():
    first = True
    for path in sys.argv[4:]:
        for k, (_, mols) in enumerate(water.read(path)):
            mols = [water.rigid(x)[0] for x in mols]
            if first:
                e1, g1 = water.gradient(mols, model)
                e2, g2 = grad(mols)
                print(f"# gradient check: dE {e2 - e1:.2e}  max dg {max(abs(a - b) for a, b in zip(g1, g2)):.2e}")
                first = False
            mols, e, f = water.descend(mols, grad, water.moved, 1e-4, limit=5000)
            r = water.report(mols, model)
            if os.environ.get("QUENCH_SAVE"):  # optional: append every quenched structure to this multi-structure xyz file
                rows = [f"{a} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}" for m in mols for a, p in zip("OHH", m)]
                with open(os.environ["QUENCH_SAVE"], "a", encoding="utf-8") as out:
                    out.write("\n".join([str(3 * len(mols)), f"model={model} n={len(mols)} E={r['energy']:.6f} kJ/mol quenched from {os.path.basename(path)} snapshot {k}"] + rows) + "\n")
            print(f"{path} {k} Eq {r['energy']:.4f} Eq-E0 {r['energy'] - E0:+.4f} force {r['force']:.1e} bonds {r['bonds']} Ih {r['Ih']} Ic {r['Ic']} core {r['core']} {'INVALID ' + ';'.join(r['errors']) if r['errors'] else ''}", flush=True)


main()
