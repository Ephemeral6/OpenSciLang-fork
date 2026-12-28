#!/usr/bin/env python3
"""Independent orbital-kernel & wide-high-acc verification for
20261227-034002-gavinnull-beb9.

Does NOT read or run any Python script from 20261227-034002-gavinnull-beb9.
Computes scale-free Keplerian (x = |z'|/s', u = v_sky' * sqrt(s')) weighted
histograms for the five orbital distributions using our own independent
vectorized Newton-Raphson Kepler solver and random seeds.
"""
import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.special import ndtr
from scipy.stats import binom

PC_AU = 206264.80624709636


def solve_kepler(M, e, iters=12):
    """Vectorized Newton-Raphson solver for E - e*sin(E) = M with bisection
    fallback for extreme-eccentricity rows so max residual < 1e-14.
    """
    # Wrap M into [0, 2*pi)
    two_pi = 2.0 * math.pi
    Mw = np.mod(M, two_pi)
    E = np.where(e > 0.8, np.where(Mw < math.pi, math.pi, math.pi), Mw + e * np.sin(Mw))
    for _ in range(iters):
        f = E - e * np.sin(E) - Mw
        fp = 1.0 - e * np.cos(E)
        step = np.clip(f / fp, -1.0, 1.0)
        E = np.clip(E - step, 0.0, two_pi)
    f = E - e * np.sin(E) - Mw
    bad = np.abs(f) > 1e-13
    if np.any(bad):
        lo = np.zeros(int(bad.sum()), dtype=np.float64)
        hi = np.full(int(bad.sum()), two_pi, dtype=np.float64)
        mb = Mw[bad]
        eb = e[bad]
        for _ in range(56):
            mid = 0.5 * (lo + hi)
            fm = mid - eb * np.sin(mid) - mb
            lo = np.where(fm < 0.0, mid, lo)
            hi = np.where(fm >= 0.0, mid, hi)
        E[bad] = 0.5 * (lo + hi)
    resid = float(np.max(np.abs(E - e * np.sin(E) - Mw)))
    return E, resid


def build_kernel(n_total, gamma, ecc_mode, seed, batch=2_000_000):
    """Build 2D weighted histogram over (x = |z'|/s', u = v_sky' * sqrt(s')).

    For dN/da propto a^(-gamma) at fixed projected separation s, each unit-orbit
    sample (a=1, GM=1) contributes weight s'^(gamma - 1).
    """
    rng = np.random.default_rng(seed)
    x_edges = np.concatenate([[0.0], np.geomspace(1e-5, 1e4, 539), [np.inf]])
    u_edges = np.linspace(0.0, 1.5, 751)  # step 0.002
    H = np.zeros((len(x_edges) - 1, len(u_edges) - 1), dtype=np.float64)

    max_resid = 0.0
    max_u = 0.0
    done = 0
    # Direct accumulators for C2/C4 checks
    w_sum = 0.0
    w_u10 = 0.0
    w_u12 = 0.0
    w_u12_sq = 0.0

    while done < n_total:
        m = min(batch, n_total - done)
        done += m
        if ecc_mode == "thermal_trunc":
            e = np.sqrt(rng.uniform(0.0, 0.999 ** 2, size=m))
        elif ecc_mode == "thermal_cap":
            e = np.minimum(np.sqrt(rng.uniform(0.0, 1.0, size=m)), 0.999)
        elif ecc_mode == "uniform_cap":
            e = np.minimum(rng.uniform(0.0, 1.0, size=m), 0.999)
        else:
            raise ValueError(ecc_mode)

        M = rng.uniform(0.0, 2.0 * math.pi, size=m)
        E, res = solve_kepler(M, e)
        if res > max_resid:
            max_resid = res

        cE = np.cos(E)
        sE = np.sin(E)
        fac = np.sqrt(1.0 - e * e)
        # Orbital-plane position & velocity (a=1, GM=1)
        r = 1.0 - e * cE
        xo = cE - e
        yo = fac * sE
        vxo = -sE / r
        vyo = fac * cE / r

        # Isotropic orientation: only the 3rd row (z-axis / LOS) of rotation matrix matters
        # Choose a uniform unit vector n_orb representing +z_sky in the orbital frame:
        #   z' = n_orb . r_orb,  v_los' = n_orb . v_orb
        nz = rng.uniform(-1.0, 1.0, size=m)
        phi = rng.uniform(0.0, 2.0 * math.pi, size=m)
        sn = np.sqrt(1.0 - nz * nz)
        nx = sn * np.cos(phi)
        ny = sn * np.sin(phi)

        zp = nx * xo + ny * yo
        vlos = nx * vxo + ny * vyo
        r2 = xo * xo + yo * yo
        v2 = vxo * vxo + vyo * vyo
        sp = np.sqrt(np.maximum(r2 - zp * zp, 1e-30))
        vsky = np.sqrt(np.maximum(v2 - vlos * vlos, 0.0))

        u = vsky * np.sqrt(sp)
        x = np.abs(zp) / sp
        w = sp ** (gamma - 1.0) if gamma != 1.0 else np.ones(m, dtype=np.float64)

        um = float(u.max())
        if um > max_u:
            max_u = um

        w_sum += float(w.sum())
        w_u10 += float(w[u > 1.0].sum())
        m12 = u > 1.2
        w_u12 += float(w[m12].sum())
        w_u12_sq += float((w[m12] ** 2).sum())

        h, _, _ = np.histogram2d(x, u, bins=[x_edges, u_edges], weights=w)
        H += h

    # Effective standard error of P(u > 1.2)
    p12 = w_u12 / w_sum
    p10 = w_u10 / w_sum
    # Simple Kish-like SE estimate for weighted indicator
    se12 = math.sqrt(max(w_u12_sq / (w_sum * w_sum) - p12 * p12 / n_total, 0.0))
    return H, x_edges, u_edges, {
        "n": n_total, "gamma": gamma, "ecc_mode": ecc_mode, "seed": seed,
        "max_kepler_resid": max_resid, "max_u": max_u,
        "P_u_gt_1": p10, "P_u_gt_12": p12, "se_P_u_gt_12": se12,
    }


def eval_single_eta(H, x_edges, u_edges, eta, b=3.0, rho=1.0):
    x_mid = 0.5 * (x_edges[:-1] + x_edges[1:])
    x_mid[-1] = 1e4  # finite cap for tail bin (tiny weight)
    u_mid = 0.5 * (u_edges[:-1] + u_edges[1:])
    pass_w = ndtr((b - eta * x_mid) / rho) - ndtr((-b - eta * x_mid) / rho)
    # Unfiltered
    w_all = H.sum()
    u_pdf0 = H.sum(axis=0) / w_all
    p10_0 = u_pdf0[u_mid > 1.0].sum()
    p12_0 = u_pdf0[u_mid > 1.2].sum()
    # Filtered
    Hf = H * pass_w[:, None]
    w_f = Hf.sum()
    keep = w_f / w_all
    u_pdf = Hf.sum(axis=0) / w_f
    x_pdf = Hf.sum(axis=1) / w_f
    p10 = u_pdf[u_mid > 1.0].sum()
    p12 = u_pdf[u_mid > 1.2].sum()
    xcdf = np.cumsum(x_pdf)
    x_med = float(np.interp(0.5, xcdf, x_edges[1:]))
    return keep, (p10 / p10_0 - 1.0), (p12 / p12_0 - 1.0), x_med


def check_wide_high_acc_binomial():
    print("\n[Wide-high-acc binomial intervals check]")
    counts = [1297, 2308, 1157]
    for label, p0, dp_list in [
        ("78cc base 0.0080892", 0.0080892, [3e-5, 3e-5, 2.1e-4]),
        ("wha pred 0.00808711", 0.00808711, [4e-5, 3.6e-5, 2.14e-4]),
    ]:
        print(f"  {label}:")
        for n, dp in zip(counts, dp_list):
            p = p0 * (1.0 + dp)
            lo_a, hi_a = binom.ppf([0.025, 0.975], n, p)
            lo_b, hi_b = binom.ppf([0.025 / 6, 1 - 0.025 / 6], n, p)
            print(f"    N={n}: p={p:.8f}, 95%=[{int(lo_a)},{int(hi_a)}], Bonf=[{int(lo_b)},{int(hi_b)}]")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--save-dir", default=".", help="Where to save .npz kernels")
    ap.add_argument("--n-samples", type=int, default=20_000_000)
    args = ap.parse_args()

    t0 = time.time()
    save_dir = Path(args.save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== INDEPENDENT ORBITAL KERNELS (N={args.n_samples:,}) ===", flush=True)

    configs = [
        ("k_g1_tr", 1.0, "thermal_trunc", 900001),
        ("k_g1_th", 1.0, "thermal_cap", 900002),
        ("k_g16_th", 1.6, "thermal_cap", 900003),
        ("k_g1_un", 1.0, "uniform_cap", 900004),
        ("k_g2_th", 2.0, "thermal_cap", 900005),
    ]
    kernels = {}
    for name, gamma, em, seed in configs:
        H, xe, ue, meta = build_kernel(args.n_samples, gamma, em, seed)
        np.savez_compressed(save_dir / f"{name}.npz", H=H, x_edges=xe, u_edges=ue)
        kernels[name] = (H, xe, ue, meta)
        print(
            f"  {name:9s}: max_res={meta['max_kepler_resid']:.2e}, max_u={meta['max_u']:.4f}, "
            f"P(u>1)={meta['P_u_gt_1']:.6f}, P(u>1.2)={meta['P_u_gt_12']:.8f} +/- {meta['se_P_u_gt_12']:.2e}",
            flush=True,
        )

    # C2 check against 78cc = 0.0080892
    print("\n[C2 check vs 78cc=0.0080892]")
    for nm in ("k_g1_th", "k_g1_tr"):
        p = kernels[nm][3]["P_u_gt_12"]
        se = kernels[nm][3]["se_P_u_gt_12"]
        print(f"  {nm}: P(u>1.2)={p:.8f}, diff={p - 0.0080892:+.8f} ({(p - 0.0080892)/se:+.2f} sigma)")

    # C3 check against a3a9 (k_g16_th, b=3)
    print("\n[C3 check vs a3a9 (gamma=1.6, thermal_cap, b=3)]")
    H16, xe16, ue16, _ = kernels["k_g16_th"]
    for eta in (1.37, 2.74, 5.49, 10.97):
        keep, dp10, dp12, xmed = eval_single_eta(H16, xe16, ue16, eta, b=3.0)
        print(f"  eta={eta:5.2f}: keep={keep:.4f}, dP1={100*dp10:+.2f}%, dP1.2={100*dp12:+.2f}%, x_med={xmed:.4f}")

    # Check unfiltered median |z|/s
    Htr, xe, ue, _ = kernels["k_g1_tr"]
    keep0, _, _, xmed0 = eval_single_eta(Htr, xe, ue, 0.0, b=3.0)
    print(f"\n[Unfiltered k_g1_tr]: keep={keep0:.6f}, median |z|/s={xmed0:.4f} (analytic 1/sqrt(3)={1/math.sqrt(3):.4f})")

    check_wide_high_acc_binomial()
    print(f"\nKERNELS DONE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
