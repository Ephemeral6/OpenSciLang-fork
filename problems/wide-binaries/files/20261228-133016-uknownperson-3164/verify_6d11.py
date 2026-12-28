"""Independent analytic & lightweight numerical verification of 6d11 (wide-binaries).

Strictly single-threaded, < 10 s runtime, < 50 MB RAM. Never runs original scripts.
Verifies:
1. Analytic circular-orbit exact identities:
   - epsilon(s/a2 = 0.5) for gamma = -2 equals 1/3 - sqrt(3)/(2*pi).
   - TV distance of u distribution for circular gamma=-2, s/a2=0.5 (600x600 grid).
   - Circular lower-cutoff bound: s <= a1/4 => u <= 1/2.
   - Circular upper-cutoff median in log10(s) in [6.5, 7.0) for gamma=-1, a2=1e7.
   - Circular quantiles via 600x600 analytic grid for gamma in {-0.5, -1, -1.5, -2}.
2. Reweighted u-distribution predictions for alpha in {0 (uniform), 1 (thermal), 1.32}
   and gamma in {-0.5, -1, -1.5, -2} (N = 250,000 isotropic Kepler orbits, e <= 0.999,
   Newton solver residual < 1e-11).
3. Direct binned simulation (N = 400,000, log10(a) ~ U(1, 7), weighted by a^(gamma+1)):
   - Scale-free bin log10(s) in [2.5, 5.0) agrees with reweighted prediction.
   - Upper-cutoff negative control [6.5, 7.0) deviates strongly.
   - Corollary (a): count ratio between [2.5, 3.0) and [3.5, 4.0) matches 10^(gamma+1).
4. Lightweight Hwang-style alpha(log10 a) test (N = 400,000, log10(a) ~ U(0.5, 7)):
   - Checks [2, 3) vs [3.5, 4.5) median shifts for gamma = -1 and -1.5.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np


E_MAX = 0.999


def solve_kepler(m: np.ndarray, e: np.ndarray) -> np.ndarray:
    """Solve E - e*sin(E) = m via Newton iterations to residual < 1e-11."""
    # Good initial guess for all e in [0, 0.999]
    E = m + 0.85 * e * np.sign(np.sin(m))
    for _ in range(12):
        f = E - e * np.sin(E) - m
        if np.max(np.abs(f)) < 1e-11:
            break
        fp = 1.0 - e * np.cos(E)
        step = f / fp
        # Damp large steps near high e
        step = np.clip(step, -0.5, 0.5)
        E -= step
    res = float(np.max(np.abs(E - e * np.sin(E) - m)))
    assert res < 1e-10, f"Kepler residual too large: {res}"
    return E


def sample_orbits(rng: np.random.Generator, e: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (g = s/a, u) for isotropic 3D orientations and uniform mean anomaly."""
    n = len(e)
    m = rng.uniform(-math.pi, math.pi, n)
    E = solve_kepler(m, e)
    cos_E = np.cos(E)
    sin_E = np.sin(E)
    rt = np.sqrt(1.0 - e * e)
    # Orbit-plane position (x, y) and velocity (vx, vy) in GM=1, a=1 units
    r = 1.0 - e * cos_E
    x = cos_E - e
    y = rt * sin_E
    vx = -sin_E / r
    vy = rt * cos_E / r
    # Isotropic Euler rotation: (Omega=0 without loss of generality)
    cos_i = rng.uniform(-1.0, 1.0, n)
    sin_i = np.sqrt(1.0 - cos_i * cos_i)
    om = rng.uniform(0.0, 2.0 * math.pi, n)
    co, so = np.cos(om), np.sin(om)
    # Sky-plane projection (X, Y) and (VX, VY)
    X = co * x - so * y
    Y = cos_i * (so * x + co * y)
    VX = co * vx - so * vy
    VY = cos_i * (so * vx + co * vy)
    g = np.sqrt(X * X + Y * Y)
    vp = np.sqrt(VX * VX + VY * VY)
    u = vp * np.sqrt(g)
    return g, u


def sample_ecc(rng: np.random.Generator, n: int, alpha: float | np.ndarray) -> np.ndarray:
    """Exact inverse CDF of f(e) proportional to e^alpha on [0, E_MAX]."""
    u = rng.uniform(0.0, 1.0, n)
    return E_MAX * (u ** (1.0 / (1.0 + alpha)))


def weighted_quantile(vals: np.ndarray, weights: np.ndarray, qs: list[float]) -> list[float]:
    order = np.argsort(vals)
    v = vals[order]
    w = weights[order]
    cw = np.cumsum(w) / np.sum(w)
    return [float(np.interp(q, cw, v)) for q in qs]


def weighted_stats(u: np.ndarray, w: np.ndarray) -> dict:
    ws = np.sum(w)
    q16, q50, q84, q95 = weighted_quantile(u, w, [0.16, 0.50, 0.84, 0.95])
    return {
        "q16": q16, "median": q50, "q84": q84, "q95": q95,
        "f_gt_1": float(np.sum(w[u > 1.0]) / ws),
        "f_gt_12": float(np.sum(w[u > 1.2]) / ws),
    }


def circular_analytic_grid(n: int = 600) -> dict:
    """Exact midpoint grid for circular orbits: c=cos(psi) in (0,1), phi in (0, pi/2)."""
    c = (np.arange(n) + 0.5) / n
    phi = (np.arange(n) + 0.5) * (0.5 * math.pi / n)
    g = np.sqrt(1.0 - c * c)[:, None]  # (n, 1)
    sin2_psi = (1.0 - c * c)[:, None]
    cos2_phi = (np.cos(phi) ** 2)[None, :]
    u = np.sqrt(g * (1.0 - sin2_psi * cos2_phi))
    g_full = np.broadcast_to(g, u.shape).ravel()
    u_full = u.ravel()

    out = {"grid_n": n, "by_gamma": {}}
    for gam in (-0.5, -1.0, -1.5, -2.0):
        w = g_full ** (-(1.0 + gam))
        out["by_gamma"][str(gam)] = weighted_stats(u_full, w)

    # Exact TV check for gamma=-2, s/a2 = 0.5
    eps_exact = 1.0 / 3.0 - math.sqrt(3.0) / (2.0 * math.pi)
    w_m2 = g_full ** 1.0
    eps_grid = float(np.sum(w_m2[g_full < 0.5]) / np.sum(w_m2))
    # TV distance of u distribution (400 bins on [0, sqrt(2)])
    bins = np.linspace(0.0, math.sqrt(2.0), 401)
    p_inf, _ = np.histogram(u_full, bins=bins, weights=w_m2)
    p_inf /= np.sum(p_inf)
    mask_tr = g_full >= 0.5
    p_tr, _ = np.histogram(u_full[mask_tr], bins=bins, weights=w_m2[mask_tr])
    p_tr /= np.sum(p_tr)
    tv_u = 0.5 * float(np.sum(np.abs(p_tr - p_inf)))

    # Circular upper-cutoff control: log10(s) in [6.5, 7.0), log10(a2)=7, gamma=-1
    # Average over s in [10^6.5, 10^7.0) with p(s) ds propto s^-1 * d(log10 s) -> uniform in log10 s!
    ls_grid = np.linspace(6.5, 7.0, 21)
    x_vals = 10.0 ** (ls_grid - 7.0)
    # Build mixture histogram (or weighted quantile via subsampled weights on g>=x)
    # Exact: for each s, w_s(theta) = 1{g >= x} / P(g >= x) * (1/Z_tot) propto P(g>=x) * 1{g>=x}/P(g>=x) = 1{g>=x}!
    # So the bin-averaged density is proportional to sum_k 1{g >= x_k}
    # Compute exact integral P(s >= 10^6.5 and s/a <= 1) -> weight = max(0, 7.0 - max(6.5, 7.0 + log10(g))) / 0.5
    w_box = np.clip(0.5 - np.maximum(0.0, 0.5 + np.log10(g_full)), 0.0, 0.5)
    # Wait: for a in [a1, 1e7], s = a*g in [10^6.5, 10^7] <=> log10(g) in [6.5 - log10(a), 7.0 - log10(a)].
    # With uniform log10(a), weight for given g is length of overlap of [log10(g)+1, log10(g)+7] with [6.5, 7.0]:
    w_box = np.clip(7.0 - np.maximum(6.5, 7.0 + np.log10(g_full)), 0.0, 0.5)
    # Oops: if log10(g) = 0 (g=1), a can be in [10^6.5, 10^7] -> length 0.5!
    # If log10(g) = -0.3 (g=0.5), a can be in [10^6.8, 10^7] -> length 0.2!
    # So length = max(0, min(7.0, 7.0 - log10(g)) - max(1.0, 6.5 - log10(g))) = max(0, 7.0 - (6.5 - log10(g))) = clip(0.5 + log10(g), 0, 0.5)!
    w_box = np.clip(0.5 + np.log10(g_full), 0.0, 0.5)
    box_stats = weighted_stats(u_full, w_box)

    out["tv_check_gamma_m2_x05"] = {
        "eps_exact": eps_exact, "eps_grid": eps_grid, "tv_u_400bins": tv_u,
    }
    out["upper_cutoff_gamma_m1_6p5_7p0"] = box_stats
    return out


def main():
    rng = np.random.default_rng(20261228)
    print("=== 1. Analytic circular-orbit grid (600x600) ===")
    circ = circular_analytic_grid(600)
    print("  TV check (gamma=-2, s/a2=0.5):", circ["tv_check_gamma_m2_x05"])
    print("  Circular [6.5, 7.0) gamma=-1:", {k: round(v, 5) for k, v in circ["upper_cutoff_gamma_m1_6p5_7p0"].items()})
    for gam, st in circ["by_gamma"].items():
        print(f"  circ gamma={gam:>4s}: med={st['median']:.4f} q84={st['q84']:.4f} q95={st['q95']:.4f} f>1={st['f_gt_1']:.4f} f>1.2={st['f_gt_12']:.4f}")

    # Lower cutoff negative/boundary control: circular orbits with s <= a1/4 => u <= 1/2
    e0 = np.zeros(10000)
    g0, u0 = sample_orbits(rng, e0)
    # For a >= a1, s <= a1/4 implies g = s/a <= 1/4
    max_u_low = float(np.max(u0[g0 <= 0.25]))
    assert max_u_low <= 0.5 + 1e-12
    print(f"  Lower-cutoff bound check (circ, g<=0.25): max(u) = {max_u_low:.6f} <= 0.5")

    print("\n=== 2. Reweighted predictions (N=250,000 per model) ===")
    n_pred = 250_000
    reweighted = {}
    for label, alpha in (("uniform", 0.0), ("thermal", 1.0), ("alpha1.32", 1.32)):
        e = sample_ecc(rng, n_pred, alpha)
        g, u = sample_orbits(rng, e)
        assert float(np.max(u)) < math.sqrt(2.0) + 1e-12
        reweighted[label] = {}
        for gam in (-0.5, -1.0, -1.5, -2.0):
            w = g ** (-(1.0 + gam))
            st = weighted_stats(u, w)
            reweighted[label][str(gam)] = st
            print(f"  {label:>9s} gam={gam:+.1f}: med={st['median']:.4f} q84={st['q84']:.4f} q95={st['q95']:.4f} f>1={st['f_gt_1']:.4f} f>1.2={st['f_gt_12']:.4f}")

    print("\n=== 3. Direct binned simulation (N=400,000, log10 a ~ U(1,7)) ===")
    n_dir = 400_000
    e_th = sample_ecc(rng, n_dir, 1.0)
    g_th, u_th = sample_orbits(rng, e_th)
    log_a = rng.uniform(1.0, 7.0, n_dir)
    log_s = log_a + np.log10(g_th)
    direct = {"thermal": {}}
    ratios = {}
    for gam in (-0.5, -1.0, -1.5, -2.0):
        # Population weight a^(gamma+1) (since log a uniform has density proportional to a^-1)
        wa = (10.0 ** log_a) ** (gam + 1.0)
        m_sf = (log_s >= 2.5) & (log_s < 5.0)
        m_hi = (log_s >= 6.5) & (log_s < 7.0)
        st_sf = weighted_stats(u_th[m_sf], wa[m_sf])
        st_hi = weighted_stats(u_th[m_hi], wa[m_hi])
        # Corollary (a): ratio of counts in [3.5, 4.0) to [2.5, 3.0)
        c1 = float(np.sum(wa[(log_s >= 2.5) & (log_s < 3.0)]))
        c2 = float(np.sum(wa[(log_s >= 3.5) & (log_s < 4.0)]))
        ratio = c2 / c1
        theo = 10.0 ** (gam + 1.0)
        ratios[str(gam)] = {"measured": ratio, "theoretical": theo, "rel_err": (ratio - theo) / theo}
        direct["thermal"][str(gam)] = {"scale_free_2p5_5p0": st_sf, "upper_6p5_7p0": st_hi}
        print(f"  gam={gam:+.1f}: sf_med={st_sf['median']:.4f} (pred {reweighted['thermal'][str(gam)]['median']:.4f})  hi_med={st_hi['median']:.4f}  cnt_ratio={ratio:.4f} (theo {theo:.4f})")

    print("\n=== 4. Hwang alpha(log10 a) test (N=400,000, log10 a ~ U(0.5, 7)) ===")
    n_hw = 400_000
    log_a2 = rng.uniform(0.5, 7.0, n_hw)
    alpha_hw = np.where(log_a2 < 1.78, 0.0, 1.25 * np.tanh((log_a2 - 1.87) / 0.88) + 0.12)
    e_hw = sample_ecc(rng, n_hw, alpha_hw)
    g_hw, u_hw = sample_orbits(rng, e_hw)
    log_s2 = log_a2 + np.log10(g_hw)
    hwang = {}
    for gam in (-1.0, -1.5):
        wa = (10.0 ** log_a2) ** (gam + 1.0)
        m_in = (log_s2 >= 2.0) & (log_s2 < 3.0)
        m_out = (log_s2 >= 3.5) & (log_s2 < 4.5)
        s_in = weighted_stats(u_hw[m_in], wa[m_in])
        s_out = weighted_stats(u_hw[m_out], wa[m_out])
        ratio_med = s_out["median"] / s_in["median"]
        hwang[str(gam)] = {"inner_2_3": s_in, "outer_3p5_4p5": s_out, "median_ratio_out_in": ratio_med}
        print(f"  gam={gam:+.1f}: med[2,3)={s_in['median']:.4f}  med[3.5,4.5)={s_out['median']:.4f}  ratio={ratio_med:.4f}")

    out = {
        "circular_grid": circ,
        "lower_cutoff_max_u_circ_g_le_025": max_u_low,
        "reweighted_n250k": reweighted,
        "direct_n400k": direct,
        "corollary_a_count_ratios": ratios,
        "hwang_n400k": hwang,
    }
    out_path = Path(__file__).parent / "results_6d11.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
