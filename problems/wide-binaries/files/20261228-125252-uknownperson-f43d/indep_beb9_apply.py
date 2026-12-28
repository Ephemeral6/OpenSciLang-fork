#!/usr/bin/env python3
"""Independent catalog verification for 20261227-034002-gavinnull-beb9.

Reads our independently extracted cat.npz (from Zenodo 4435257 FITS),
wide-high-acc's pairs.csv, and our independently built orbital kernels.
Does NOT read or run any Python script from 20261227-034002-gavinnull-beb9.
"""
import argparse
import csv
import math
import time
from pathlib import Path

import numpy as np
from scipy.special import ndtr

PC_AU = 206264.80624709636


def inflation_factor_eq16(G):
    """El-Badry, Rix & Heintz (2021) Eq. (16) parallax error inflation factor."""
    Gc = np.clip(G, 7.0, 21.0)
    return 0.21 * np.exp(-((Gc - 12.65) / 0.90) ** 2) + 1.141 + 0.0040 * Gc - 0.00062 * Gc * Gc


def load_kernel(path):
    z = np.load(path)
    H = z["H"]
    xe = z["x_edges"]
    ue = z["u_edges"]
    x_mid = 0.5 * (xe[:-1] + xe[1:])
    x_mid[-1] = 1e4
    u_mid = 0.5 * (ue[:-1] + ue[1:])
    return H, xe, ue, x_mid, u_mid


def precompute_u_profile(H, u_mid):
    """Return unfiltered (P10_0, P12_0, x_med_0) and per-x-bin weighted sums."""
    w_x = H.sum(axis=1)
    w_all = w_x.sum()
    u_pdf0 = H.sum(axis=0) / w_all
    p10_0 = float(u_pdf0[u_mid > 1.0].sum())
    p12_0 = float(u_pdf0[u_mid > 1.2].sum())
    w_x_p10 = H[:, u_mid > 1.0].sum(axis=1)
    w_x_p12 = H[:, u_mid > 1.2].sum(axis=1)
    return w_x, w_x_p10, w_x_p12, w_all, p10_0, p12_0


def eval_sample_multi(eta, b, rho, kernel_names, k_data, xe):
    """Compute sample-averaged conditional distribution across ALL kernels in one
    pass, computing ndtr() once per chunk (5x faster on ALL N=1.82M).
    """
    n = len(eta)
    x_mid = k_data[kernel_names[0]][6]
    pass_sums = {nm: np.zeros_like(k_data[nm][0]) for nm in kernel_names}
    keep_sums = {nm: 0.0 for nm in kernel_names}
    chunk = 50000
    for i in range(0, n, chunk):
        e_c = eta[i:i + chunk, None]
        b_c = b[i:i + chunk, None]
        r_c = rho[i:i + chunk, None] if isinstance(rho, np.ndarray) else rho
        w = ndtr((b_c - e_c * x_mid[None, :]) / r_c) - ndtr((-b_c - e_c * x_mid[None, :]) / r_c)
        for nm in kernel_names:
            w_x, _, _, w_all, _, _, _ = k_data[nm][:7]
            w_pair = w * w_x[None, :]
            k_pair = w_pair.sum(axis=1)
            keep_sums[nm] += float(k_pair.sum() / w_all)
            pass_sums[nm] += (w_pair / np.maximum(k_pair[:, None], 1e-300)).sum(axis=0)

    out = {}
    eta_med = float(np.median(eta))
    eta_p90 = float(np.percentile(eta, 90))
    frac_gt_1 = float(np.mean(eta > 1.0))
    for nm in kernel_names:
        w_x, w_x_p10, w_x_p12, _, p10_0, p12_0, _ = k_data[nm][:7]
        x_pdf = pass_sums[nm] / n
        p10 = float((x_pdf * (w_x_p10 / np.maximum(w_x, 1e-300))).sum())
        p12 = float((x_pdf * (w_x_p12 / np.maximum(w_x, 1e-300))).sum())
        xcdf = np.cumsum(x_pdf)
        x_med = float(np.interp(0.5, xcdf, xe[1:]))
        out[nm] = {
            "n": int(n),
            "eta_med": eta_med,
            "eta_p90": eta_p90,
            "frac_gt_1": frac_gt_1,
            "keep_mean": keep_sums[nm] / n,
            "dP10": p10 / p10_0 - 1.0,
            "dP12": p12 / p12_0 - 1.0,
            "x_med": x_med,
        }
    return out


def eval_sample(eta, b, rho, H_data, xe):
    return eval_sample_multi(eta, b, rho, ("k",), {"k": H_data}, xe)["k"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cat_npz")
    ap.add_argument("pairs_csv")
    ap.add_argument("kernel_dir")
    args = ap.parse_args()

    t0 = time.time()
    print("=== INDEPENDENT CATALOG VERIFICATION: 20261227-034002-gavinnull-beb9 ===", flush=True)
    cat = np.load(args.cat_npz)
    sid1 = cat["source_id1"]
    sid2 = cat["source_id2"]
    plx1 = cat["parallax1"].astype(np.float64)
    plx2 = cat["parallax2"].astype(np.float64)
    e1 = cat["parallax_error1"].astype(np.float64)
    e2 = cat["parallax_error2"].astype(np.float64)
    poe1 = cat["parallax_over_error1"].astype(np.float64)
    poe2 = cat["parallax_over_error2"].astype(np.float64)
    G1 = cat["phot_g_mean_mag1"].astype(np.float64)
    G2 = cat["phot_g_mean_mag2"].astype(np.float64)
    ruwe1 = cat["ruwe1"].astype(np.float64)
    ruwe2 = cat["ruwe2"].astype(np.float64)
    aps1 = cat["astrometric_params_solved1"]
    aps2 = cat["astrometric_params_solved2"]
    theta_deg = cat["pairdistance"].astype(np.float64)
    sep_au = cat["sep_AU"].astype(np.float64)
    R = cat["R_chance_align"].astype(np.float64)

    N = len(sid1)
    theta_arcsec = theta_deg * 3600.0
    sig_dplx = np.hypot(e1, e2)
    z_plx = np.abs(plx1 - plx2) / sig_dplx
    b = np.where(theta_arcsec > 4.0, 3.0, 6.0)
    eta = (plx1 * plx1 * (sep_au / PC_AU) / 1000.0) / sig_dplx

    # Verify sep_AU == theta_arcsec * 1000 / plx1
    sep_ratio = sep_au / (theta_arcsec * 1000.0 / plx1)
    print(f"\n[Catalog stats] N={N:,}, median sep_AU/(theta*1000/plx1)={np.median(sep_ratio):.6f}")

    # C1 threshold check
    m_gt4 = theta_arcsec > 4.0
    m_le4 = ~m_gt4
    n_fail = int(np.sum(z_plx >= b))
    n_fail_b3 = int(np.sum(z_plx >= 3.0))
    print("\n[C1: Catalog parallax threshold check]")
    print(f"  fail (b=3 if th>4\" else 6): {n_fail} / {N:,}")
    print(f"  max |dplx|/sig (th>4\"): {z_plx[m_gt4].max():.7f}")
    print(f"  max |dplx|/sig (th<=4\"): {z_plx[m_le4].max():.5f}")
    print(f"  fraction passing flat b=3: {100.0 * (1.0 - n_fail_b3 / N):.2f}%")

    # Define samples
    m_Q = (
        (ruwe1 > 0.0) & (ruwe1 < 1.4) & (ruwe2 > 0.0) & (ruwe2 < 1.4)
        & (aps1 == 31) & (aps2 == 31)
        & (poe1 > 20.0) & (poe2 > 20.0)
        & (R < 0.1) & (plx1 > 4.0)
    )
    m_Q100 = m_Q & (plx1 > 10.0)

    # Match wide-high-acc pairs.csv by (source_id1, source_id2)
    idx_map = {}
    # Fast packed key using dict only if needed -> use structured/zip loop or pandas
    # Check using unique source_id1 lookup for speed (handle duplicates safely)
    from collections import defaultdict
    s1_to_rows = defaultdict(list)
    for idx in range(N):
        s1_to_rows[int(sid1[idx])].append(idx)
    ha_rows = list(csv.DictReader(open(args.pairs_csv, encoding="utf-8")))
    ha_idx = []
    ha_bin = []
    for row in ha_rows:
        s1 = int(row["source_id1"])
        s2 = int(row["source_id2"])
        found = None
        for ridx in s1_to_rows.get(s1, ()):
            if int(sid2[ridx]) == s2:
                found = ridx
                break
        if found is None:
            raise KeyError(f"Unmatched HA pair ({s1}, {s2})")
        ha_idx.append(found)
        ha_bin.append(row["bin_au"])
    ha_idx = np.array(ha_idx, dtype=np.int64)
    ha_bin = np.array(ha_bin)
    print(f"  Matched HA pairs: {len(ha_idx)} / {len(ha_rows)} (bins: {sorted(set(ha_bin))})")

    # Load kernels
    kdir = Path(args.kernel_dir)
    k_data = {}
    for name in ("k_g1_tr", "k_g1_th", "k_g16_th", "k_g1_un", "k_g2_th"):
        H, xe, ue, xm, um = load_kernel(kdir / f"{name}.npz")
        k_data[name] = (*precompute_u_profile(H, um), xm, xe)

    def kd_tuple(name):
        return k_data[name][:7]

    def xe_of(name):
        return k_data[name][7]

    # Sample subsets matching beb9 main table
    subsets = [
        ("ALL", np.ones(N, dtype=bool), None),
        ("Q", m_Q, None),
        ("HA 250-500", ha_idx[ha_bin == "250-500"], "idx"),
        ("HA 500-1000", ha_idx[ha_bin == "500-1000"], "idx"),
        ("HA 1000-1500", ha_idx[ha_bin == "1000-1500"], "idx"),
        ("Q 2-30k", m_Q & (sep_au >= 2000) & (sep_au < 30000), None),
        ("Q100 2-30k", m_Q100 & (sep_au >= 2000) & (sep_au < 30000), None),
        ("Q 20-30k", m_Q & (sep_au >= 20000) & (sep_au < 30000), None),
        ("Q 30-50k", m_Q & (sep_au >= 30000) & (sep_au < 50000), None),
        ("Q100 10-20k", m_Q100 & (sep_au >= 10000) & (sep_au < 20000), None),
        ("Q100 20-30k", m_Q100 & (sep_au >= 20000) & (sep_au < 30000), None),
        ("Q100 30-50k", m_Q100 & (sep_au >= 30000) & (sep_au < 50000), None),
    ]

    print("\n[Main table: eta stats & dP_1.2 across kernels (rho=1)]", flush=True)
    print(f"  {'Sample':13s} {'N':>9s} {'med':>7s} {'p90':>7s} {'>1%':>7s} {'g1_tr':>8s} {'g1_th':>8s} {'g1_un':>8s} {'g16':>7s} {'g2':>7s} {'x_med':>6s}")
    f1 = inflation_factor_eq16(G1)
    f2 = inflation_factor_eq16(G2)
    rho_inf = np.hypot(f1 * e1, f2 * e2) / sig_dplx
    print(f"  rho_eq16 median: ALL={np.median(rho_inf):.4f}, Q={np.median(rho_inf[m_Q]):.4f}, Q100_20-30k={np.median(rho_inf[m_Q100 & (sep_au>=20000) & (sep_au<30000)]):.4f}")

    k_names = ("k_g1_tr", "k_g1_th", "k_g1_un", "k_g16_th", "k_g2_th")
    for label, sel, mode in subsets:
        e_s = eta[sel]
        b_s = b[sel]
        res = eval_sample_multi(e_s, b_s, 1.0, k_names, k_data, xe_of("k_g1_tr"))
        r_tr, r_th, r_un, r_16, r_20 = (res[nm] for nm in k_names)
        print(
            f"  {label:13s} {r_tr['n']:9d} {r_tr['eta_med']:7.5f} {r_tr['eta_p90']:7.4f} "
            f"{100*r_tr['frac_gt_1']:6.3f}% {100*r_tr['dP12']:+7.3f}% {100*r_th['dP12']:+7.3f}% "
            f"{100*r_un['dP12']:+7.3f}% {100*r_16['dP12']:+6.3f}% {100*r_20['dP12']:+6.3f}% {r_tr['x_med']:6.4f}",
            flush=True,
        )

    # Extra checks: count of eta>1 in Q 2-30k all within 100 pc? frac eta>1.4 in Q and Q100 2-30k
    m_q230 = m_Q & (sep_au >= 2000) & (sep_au < 30000)
    m_q230_gt1 = m_q230 & (eta > 1.0)
    print(f"\n[Extra counts]")
    print(f"  Q 2-30k eta>1: {int(m_q230_gt1.sum())}, within 100 pc (plx1>10): {int((m_q230_gt1 & (plx1 > 10.0)).sum())}")
    print(f"  Q all eta>1.4: {100*np.mean(eta[m_Q] > 1.4):.3f}%, Q100 2-30k eta>1.4: {100*np.mean(eta[m_Q100 & (sep_au >= 2000) & (sep_au < 30000)] > 1.4):.2f}%")
    print(f"  ALL bins max dP12 check (250-500 .. 30-50k):")
    for lo, hi in ((250, 500), (500, 1000), (1000, 1500), (2000, 5000), (5000, 10000), (10000, 20000), (20000, 30000), (30000, 50000)):
        mb = (sep_au >= lo) & (sep_au < hi)
        if mb.any():
            rb = eval_sample(eta[mb], b[mb], 1.0, kd_tuple("k_g1_tr"), xe_of("k_g1_tr"))
            print(f"    ALL {lo}-{hi}: N={rb['n']}, dP12={100*rb['dP12']:+.4f}%")

    # Eq. 16 inflation & correlation sensitivity on key bins
    print("\n[Sensitivity: Eq. (16) inflation & parallax correlation c]")
    key_sets = [
        ("HA 500-1000", ha_idx[ha_bin == "500-1000"]),
        ("HA 1000-1500", ha_idx[ha_bin == "1000-1500"]),
        ("Q100 20-30k", m_Q100 & (sep_au >= 20000) & (sep_au < 30000)),
        ("Q100 30-50k", m_Q100 & (sep_au >= 30000) & (sep_au < 50000)),
    ]
    for label, sel in key_sets:
        r0 = eval_sample(eta[sel], b[sel], 1.0, kd_tuple("k_g1_tr"), xe_of("k_g1_tr"))
        ri = eval_sample(eta[sel], b[sel], rho_inf[sel], kd_tuple("k_g1_tr"), xe_of("k_g1_tr"))
        rho_p5 = np.sqrt(1.0 - 2.0 * 0.5 * e1[sel] * e2[sel] / (e1[sel] ** 2 + e2[sel] ** 2))
        rho_m2 = np.sqrt(1.0 - 2.0 * (-0.2) * e1[sel] * e2[sel] / (e1[sel] ** 2 + e2[sel] ** 2))
        rp5 = eval_sample(eta[sel], b[sel], rho_p5, kd_tuple("k_g1_tr"), xe_of("k_g1_tr"))
        rm2 = eval_sample(eta[sel], b[sel], rho_m2, kd_tuple("k_g1_tr"), xe_of("k_g1_tr"))
        print(
            f"  {label:13s}: base={100*r0['dP12']:+.4f}%, eq16={100*ri['dP12']:+.4f}% (med_rho={np.median(rho_inf[sel]):.3f}, rel={100*(ri['dP12']/r0['dP12']-1):+.1f}%), "
            f"c=+0.5={100*rp5['dP12']:+.4f}%, c=-0.2={100*rm2['dP12']:+.4f}%"
        )

    print(f"\nALL DONE in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
