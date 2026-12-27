"""Newtonian projection model with the El-Badry et al. (2021) parallax-consistency cut.

Usage: python plxsel_model.py OUT.json [N]

Units: a = GM = 1 (time unit 1/n).  For each orbit we get g = s/a, u = v_perp*sqrt(s/GM),
zeta = |z|/s (line-of-sight separation over projected separation).
Scale-free conditional law at fixed s (GavinNull 6d11): weight w = g^-(1+gamma),
optionally times 1{g >= x} for a sharp outer cut a2 = s/x.

Parallax cut (El-Badry, Rix & Heintz 2021, eq. 2): keep if |dvarpi_obs| < b*sigma_dvarpi.
To first order dvarpi_true = eta*zeta*sigma_dvarpi with eta = s*varpi^2/(1000*206265 au)/sigma_dvarpi
(s in au, varpi and sigma in mas; their Sec. 5 depth scale dvarpi_true, eq. 13 of the arXiv PDF, written with s), so for Gaussian noise of width f*sigma_dvarpi
  K(eta*zeta) = Phi((b - eta*zeta)/f) - Phi((-b - eta*zeta)/f).
For each eta on a grid we report keep(eta) = E[wK]/E[w], P(u>u0 | kept) and the weighted median.
"""
import json
import sys

import numpy as np
from scipy.special import ndtr

SEED = 20261227
N = 4_000_000  # overridden by argv[2] in main()
NB = 16  # batches for standard errors
ETA = np.concatenate([[0.0], np.logspace(-3, 2, 51)])
U0 = (1.0, 1.2)


def kepler(M, e):
    E = M + 0.85 * e * np.sign(np.sin(M))  # Danby starting value
    for _ in range(100):
        f = E - e * np.sin(E) - M
        E -= f / (1 - e * np.cos(E))
    res = np.max(np.abs(E - e * np.sin(E) - M))
    assert res < 1e-10, res
    return E


def orbits(rng, n, emodel):
    U = rng.random(n)
    if emodel == "thermal999":
        e = 0.999 * np.sqrt(U)
    elif emodel == "uniform999":
        e = 0.999 * U
    elif emodel == "a132_999":
        e = 0.999 * U ** (1 / 2.32)
    elif emodel == "circular":
        e = np.zeros(n)
    else:
        raise ValueError(emodel)
    M = rng.uniform(-np.pi, np.pi, n)
    E = kepler(M, e)
    q = np.sqrt(1 - e * e)
    R = 1 - e * np.cos(E)
    pos = np.stack([np.cos(E) - e, q * np.sin(E), np.zeros(n)], 1)
    vel = np.stack([-np.sin(E) / R, q * np.cos(E) / R, np.zeros(n)], 1)
    # isotropic orientation: random unit quaternion -> rotation matrix
    h = rng.normal(size=(n, 4))
    h /= np.linalg.norm(h, axis=1, keepdims=True)
    w0, x, y, z = h.T
    Rm = np.empty((n, 3, 3))
    Rm[:, 0, 0] = 1 - 2 * (y * y + z * z); Rm[:, 0, 1] = 2 * (x * y - z * w0); Rm[:, 0, 2] = 2 * (x * z + y * w0)
    Rm[:, 1, 0] = 2 * (x * y + z * w0); Rm[:, 1, 1] = 1 - 2 * (x * x + z * z); Rm[:, 1, 2] = 2 * (y * z - x * w0)
    Rm[:, 2, 0] = 2 * (x * z - y * w0); Rm[:, 2, 1] = 2 * (y * z + x * w0); Rm[:, 2, 2] = 1 - 2 * (x * x + y * y)
    P = np.einsum("nij,nj->ni", Rm, pos)
    V = np.einsum("nij,nj->ni", Rm, vel)
    g = np.hypot(P[:, 0], P[:, 1])  # line of sight = third axis
    u = np.hypot(V[:, 0], V[:, 1]) * np.sqrt(g)
    zeta = np.abs(P[:, 2]) / g
    return g, u, zeta


def wquant(xs, ws, p):
    """weighted quantile; xs and ws already sorted by x"""
    c = np.cumsum(ws)
    return float(xs[np.searchsorted(c, p * c[-1])])


def run(emodel, gamma, b, f, xcut, g, u, zeta):
    w = g ** (-(1 + gamma))
    if xcut > 0:
        w = w * (g >= xcut)
    out = []
    bidx = np.arange(len(g)) % NB
    o = np.argsort(u)
    us = u[o]
    for eta in ETA:
        K = ndtr((b - eta * zeta) / f) - ndtr((-b - eta * zeta) / f)
        wk = w * K
        row = {"eta": float(eta), "keep": float(wk.sum() / w.sum()),
               "median": wquant(us, wk[o], 0.5), "median_nocut": None}
        for u0 in U0:
            t = u > u0
            num = np.bincount(bidx, wk * t, NB)
            den = np.bincount(bidx, wk, NB)
            num0 = np.bincount(bidx, w * t, NB)
            den0 = np.bincount(bidx, w, NB)
            with np.errstate(invalid="ignore", divide="ignore"):
                ratio_b = (num / den) / (num0 / den0)
            row[f"P_u>{u0}"] = float(num.sum() / den.sum())
            row[f"P_u>{u0}_nocut"] = float(num0.sum() / den0.sum())
            ok = row[f"P_u>{u0}_nocut"] > 0
            row[f"ratio_u>{u0}"] = row[f"P_u>{u0}"] / row[f"P_u>{u0}_nocut"] if ok else None
            row[f"ratio_u>{u0}_se"] = float(ratio_b.std(ddof=1) / np.sqrt(NB)) if ok else None
        row["median_nocut"] = wquant(us, w[o], 0.5)
        out.append(row)
    return {"emodel": emodel, "gamma": gamma, "b": b, "f": f, "xcut": xcut, "grid": out}


def main():
    global N
    if len(sys.argv) > 2:
        N = int(float(sys.argv[2]))
    rng = np.random.default_rng(SEED)
    res = {"seed": SEED, "N": N, "numpy": np.__version__, "models": []}
    cache = {}
    configs = []
    for em in ("thermal999", "uniform999", "a132_999"):
        for gam in (-1.0, -1.5):
            for b in (3.0, 6.0):
                configs.append((em, gam, b, 1.0, 0.0))
    for gam in (-1.0, -1.5):
        configs.append(("thermal999", gam, 3.0, 1.3, 0.0))  # reported errors 30% too small
    configs.append(("thermal999", -1.6, 3.0, 1.0, 0.0))
    configs.append(("thermal999", -1.6, 3.0, 1.0, 0.2))  # a3a9 set-up: a in [2e3,1e5] au, s = 20 kau
    configs.append(("circular", -1.0, 3.0, 1.0, 0.0))
    for em, gam, b, f, xc in configs:
        if em not in cache:
            cache[em] = orbits(rng, N, em)
            g, u, z = cache[em]
            assert u.max() < np.sqrt(2), u.max()
        g, u, z = cache[em]
        res["models"].append(run(em, gam, b, f, xc, g, u, z))
        m = res["models"][-1]["grid"]
        print(em, gam, b, f, xc, "eta=0 keep", round(m[0]["keep"], 6), "ratio", m[0]["ratio_u>1.0"], flush=True)
    with open(sys.argv[1], "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
