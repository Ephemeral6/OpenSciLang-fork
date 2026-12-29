#!/usr/bin/env python3
"""Independent verification for pool/legacy-f205647a7c32 (Fairuschin et al. Sensors 2021).

Uses dimensionless Rayleigh-Lamb dispersion (xi = k*h, Omega = w*h/cT, kappa = cL/cT)
with implicit differentiation for exact group velocity cg = dOmega/dxi * cT,
avoiding finite-difference noise on df and independently cross-checking the
Chebyshev SCM (N=16) and scale invariance y(f; s*cL, s*cT, s*h) == y(f; cL, cT, h).
"""

import math
import numpy as np
from scipy.linalg import eig
from scipy.optimize import brentq, least_squares


def rl_dimless(xi: float, om: float, kap: float, sym: bool) -> float:
    """Dimensionless Rayleigh-Lamb equation in (xi = k*h, om = w*h/cT, kap = cL/cT)."""
    p = np.lib.scimath.sqrt((om / kap) ** 2 - xi ** 2)
    q = np.lib.scimath.sqrt(om ** 2 - xi ** 2)
    a, b = 0.5 * p, 0.5 * q
    # sinc-safe sin(x)/x
    sp = np.sin(a) / p if abs(p) > 1e-13 else 0.5
    sq = np.sin(b) / q if abs(q) > 1e-13 else 0.5
    if sym:
        val = (q ** 2 - xi ** 2) ** 2 * np.cos(a) * sq + 4.0 * xi ** 2 * p * np.sin(a) * np.cos(b)
    else:
        val = (q ** 2 - xi ** 2) ** 2 * sp * np.cos(b) + 4.0 * xi ** 2 * np.cos(a) * q * np.sin(b)
    return float(np.real(val))


def rl_dimless_vec(xi: np.ndarray, om: float, kap: float, sym: bool) -> np.ndarray:
    """Vectorized dimensionless Rayleigh-Lamb equation."""
    xi_c = np.asarray(xi, dtype=np.float64)
    p = np.lib.scimath.sqrt((om / kap) ** 2 - xi_c ** 2)
    q = np.lib.scimath.sqrt(om ** 2 - xi_c ** 2)
    a, b = 0.5 * p, 0.5 * q
    sp = np.where(np.abs(p) > 1e-13, np.sin(a) / np.where(np.abs(p) > 1e-13, p, 1.0), 0.5)
    sq = np.where(np.abs(q) > 1e-13, np.sin(b) / np.where(np.abs(q) > 1e-13, q, 1.0), 0.5)
    if sym:
        val = (q ** 2 - xi_c ** 2) ** 2 * np.cos(a) * sq + 4.0 * xi_c ** 2 * p * np.sin(a) * np.cos(b)
    else:
        val = (q ** 2 - xi_c ** 2) ** 2 * sp * np.cos(b) + 4.0 * xi_c ** 2 * np.cos(a) * q * np.sin(b)
    return np.real(val)


def rl_xi_root(om: float, kap: float, sym: bool) -> float:
    if sym:
        grid = np.linspace((om / kap) * 1.0001, om * 0.9999, 1000)
    else:
        grid = np.linspace(om * 1.0001, om * 20.0, 2000)
    vals = rl_dimless_vec(grid, om, kap, sym)
    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    i = int(idx[0] if sym else idx[-1])
    return float(brentq(lambda x: rl_dimless(x, om, kap, sym), grid[i], grid[i + 1], xtol=1e-14, rtol=1e-15))


def rl_cg_ratio_implicit(f: float, cL: float, cT: float, h: float) -> tuple[float, float, float]:
    """Compute cA0, cS0, y=cS0/cA0 via implicit differentiation of F(xi, Omega) = 0."""
    kap = cL / cT
    om = 2.0 * math.pi * f * h / cT

    def mode_cg(sym: bool) -> float:
        xi = rl_xi_root(om, kap, sym)
        dxi = max(1e-5 * xi, 1e-7)
        dom = max(1e-5 * om, 1e-7)
        dF_dxi = (rl_dimless(xi + dxi, om, kap, sym) - rl_dimless(xi - dxi, om, kap, sym)) / (2.0 * dxi)
        dF_dom = (rl_dimless(xi, om + dom, kap, sym) - rl_dimless(xi, om - dom, kap, sym)) / (2.0 * dom)
        return float((-dF_dxi / dF_dom) * cT)

    ca0 = mode_cg(False)
    cs0 = mode_cg(True)
    return ca0, cs0, cs0 / ca0


def cheb(N: int) -> np.ndarray:
    x = np.cos(np.pi * np.arange(N) / (N - 1))
    c = np.ones(N)
    c[0] = c[-1] = 2.0
    c *= (-1.0) ** np.arange(N)
    dX = x[:, None] - x[None, :]
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N))
    D -= np.diag(D.sum(axis=1))
    return D


def scm_cg(f: float, mode: int, cL: float, cT: float, h: float, N: int = 16) -> float:
    D1 = cheb(N) * (2.0 / h)
    D2 = D1 @ D1
    I = np.eye(N)
    Z = np.zeros((N, N))
    alpha = 0.5 * (cL ** 2) / (cT ** 2) - 1.0
    w_tgt = 2.0 * math.pi * f

    def omegas(k: float) -> np.ndarray:
        L = np.block([[D2 - (k ** 2) * I, Z], [Z, D2 - (k ** 2) * I]])
        M = np.block([[-I / (cL ** 2), Z], [Z, -I / (cT ** 2)]])
        S = np.block([[-2.0 * k * D1, D2 + (k ** 2) * I], [(alpha + 1.0) * D2 - alpha * (k ** 2) * I, -k * D1]])
        for r in (0, N - 1, N, 2 * N - 1):
            L[r, :] = S[r, :]
            M[r, :] = 0.0
        w2 = eig(L, M, right=False)
        w2 = w2[np.isfinite(w2)]
        w2 = w2[(np.abs(w2.imag) < 1e-6 * np.abs(w2.real) + 1e-6) & (w2.real > 0)].real
        om = np.sort(np.sqrt(w2))
        return om[om > 0.01 * cT * k]

    lo, hi = (w_tgt / cT * 1.0001, w_tgt / 200.0) if mode == 0 else (w_tgt / cL * 1.0001, w_tgt / cT * 0.9999)
    k = float(brentq(lambda kv: float(omegas(kv)[mode]) - w_tgt, lo, hi, xtol=1e-11, rtol=1e-12))
    dk = k * 1e-3
    return float((omegas(k + dk)[mode] - omegas(k - dk)[mode]) / (2.0 * dk))


def main() -> None:
    ref = (6350.0, 3100.0, 1.00e-3)
    tab1 = (6418.44, 3121.98, 1.01e-3)
    freqs = np.linspace(110e3, 200e3, 10)

    print("[1] Analytic dimensionless Rayleigh-Lamb (implicit diff) vs SCM (N=16)")
    for f in (110e3, 155e3, 200e3):
        ca_r, cs_r, y_r = rl_cg_ratio_implicit(f, *ref)
        ca_s = scm_cg(f, 0, *ref)
        cs_s = scm_cg(f, 1, *ref)
        print(f"  f={f/1e3:.0f} kHz: A0 rl={ca_r:.3f} scm={ca_s:.3f} | S0 rl={cs_r:.3f} scm={cs_s:.3f} | y rl={y_r:.6f} scm={cs_s/ca_s:.6f}")

    y_ref = np.array([rl_cg_ratio_implicit(float(f), *ref)[2] for f in freqs])
    print(f"  y_ref (110..200 kHz): {np.round(y_ref, 4).tolist()}")
    print(f"  endpoints: y(110k)={y_ref[0]:.8f}, y(200k)={y_ref[-1]:.8f}")

    print("\n[2] Exact scale invariance y(f; s*cL, s*cT, s*h) == y(f; cL, cT, h)")
    for s in (0.95, 1.01, 1.05):
        ys = np.array([rl_cg_ratio_implicit(float(f), ref[0] * s, ref[1] * s, ref[2] * s)[2] for f in freqs])
        print(f"  s={s}: max|dy|={np.max(np.abs(ys - y_ref)):.3e}")

    y_t1 = np.array([rl_cg_ratio_implicit(float(f), *tab1)[2] for f in freqs])
    print(f"  Table 1 vs ref: max|dy|={np.max(np.abs(y_t1 - y_ref)):.8f}")
    print(f"  ratios cL/cT: ref={ref[0]/ref[1]:.5f}, tab1={tab1[0]/tab1[1]:.5f}; h/cT(ns): ref={ref[2]/ref[1]*1e9:.3f}, tab1={tab1[2]/tab1[1]*1e9:.3f}")
    s_geom = (tab1[0] / ref[0] * tab1[1] / ref[1] * tab1[2] / ref[2]) ** (1.0 / 3.0)
    yp = np.array([rl_cg_ratio_implicit(float(f), ref[0] * s_geom, ref[1] * s_geom, ref[2] * s_geom)[2] for f in freqs])
    print(f"  on-ridge s={s_geom:.5f}: max|dy|={np.max(np.abs(yp - y_ref)):.3e}")

    print("\n[3] Jacobian SVD & Euler homogeneous degree-0 check")
    th = np.array([ref[0] / 1e3, ref[1] / 1e3, ref[2] * 1e3])
    yv = lambda t: np.array([rl_cg_ratio_implicit(float(f), t[0] * 1e3, t[1] * 1e3, t[2] * 1e-3)[2] for f in freqs])
    J = np.zeros((len(freqs), 3))
    for j in range(3):
        e = np.zeros(3)
        e[j] = 1e-3 * th[j]
        J[:, j] = (yv(th + e) - yv(th - e)) / (2.0 * e[j])
    _, sv, Vt = np.linalg.svd(J)
    print(f"  singular values: {[f'{v:.3e}' for v in sv]}")
    print(f"  max|J @ theta| = {np.max(np.abs(J @ th)):.3e}")
    print(f"  null/null[0]={np.round(Vt[-1]/Vt[-1][0], 4).tolist()} vs theta/theta[0]={np.round(th/th[0], 4).tolist()}")

    print("\n[4] Independent TRF fits (seed=42, different starts from original)")
    rng = np.random.default_rng(42)
    lo, hi = np.array([5.0, 2.5, 0.90]), np.array([7.0, 3.5, 1.10])
    for i in range(5):
        x0 = lo + rng.uniform(0.1, 0.9, 3) * (hi - lo)
        r = least_squares(lambda t: yv(t) - y_ref, x0, bounds=(lo, hi), method="trf", diff_step=1e-5, xtol=1e-12, ftol=1e-12, gtol=1e-12)
        t = r.x
        print(f"  fit {i}: cL={t[0]*1e3:.1f} cT={t[1]*1e3:.1f} h={t[2]:.4f} mm cost={r.cost:.1e} cL/cT={t[0]/t[1]:.5f} h/cT={t[2]/t[1]*1e3:.3f} ns")

    print("\n[5] Table 1 & Table 2 scale-invariant cL/h rounding sensitivity")
    t1_val = 6418.44 / 1.01
    t1_lo = 6418.44 / 1.015
    t1_hi = 6418.44 / 1.005
    print(f"  Table 1 cL/h: {t1_val:.2f} vs ref 6350.00 -> {(t1_val/6350-1)*100:+.3f}% (h in [1.005,1.015]: [{(t1_lo/6350-1)*100:+.3f}%, {(t1_hi/6350-1)*100:+.3f}%])")
    t2_val = 6876.13 / 0.97
    t2_lo = 6876.13 / 0.975
    t2_hi = 6876.13 / 0.965
    print(f"  Table 2 cL/h: {t2_val:.2f} vs ref 6718.75 -> {(t2_val/6718.75-1)*100:+.2f}% (h in [0.965,0.975]: [{(t2_lo/6718.75-1)*100:+.2f}%, {(t2_hi/6718.75-1)*100:+.2f}%])")
    print(f"  Table 2 cL/cT={6876.13/3151.11:.4f}, h/cT={0.97e-3/3151.11*1e9:.2f} ns")
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
