#!/usr/bin/env python3
"""Lightweight single-threaded sensitivity check (Eq. 16 & correlation c)
for the 4 key bins of 20261227-034002-gavinnull-beb9.
"""
import argparse
import csv
from collections import defaultdict
import numpy as np
from indep_beb9_apply import (
    PC_AU, eval_sample, inflation_factor_eq16, load_kernel, precompute_u_profile
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cat_npz")
    ap.add_argument("pairs_csv")
    ap.add_argument("k_g1_tr_npz")
    args = ap.parse_args()

    cat = np.load(args.cat_npz)
    sid1, sid2 = cat["source_id1"], cat["source_id2"]
    plx1 = cat["parallax1"].astype(np.float64)
    e1 = cat["parallax_error1"].astype(np.float64)
    e2 = cat["parallax_error2"].astype(np.float64)
    poe1 = cat["parallax_over_error1"].astype(np.float64)
    poe2 = cat["parallax_over_error2"].astype(np.float64)
    G1 = cat["phot_g_mean_mag1"].astype(np.float64)
    G2 = cat["phot_g_mean_mag2"].astype(np.float64)
    r1 = cat["ruwe1"].astype(np.float64)
    r2 = cat["ruwe2"].astype(np.float64)
    aps1 = cat["astrometric_params_solved1"]
    aps2 = cat["astrometric_params_solved2"]
    th = cat["pairdistance"].astype(np.float64) * 3600.0
    sep = cat["sep_AU"].astype(np.float64)
    R = cat["R_chance_align"].astype(np.float64)
    sig = np.hypot(e1, e2)
    b = np.where(th > 4.0, 3.0, 6.0)
    eta = (plx1 * plx1 * (sep / PC_AU) / 1000.0) / sig
    rho_inf = np.hypot(inflation_factor_eq16(G1) * e1, inflation_factor_eq16(G2) * e2) / sig
    m_Q100 = (
        (r1 > 0) & (r1 < 1.4) & (r2 > 0) & (r2 < 1.4)
        & (aps1 == 31) & (aps2 == 31)
        & (poe1 > 20) & (poe2 > 20) & (R < 0.1) & (plx1 > 10.0)
    )

    s1_map = defaultdict(list)
    for i in range(len(sid1)):
        s1_map[int(sid1[i])].append(i)
    ha_idx, ha_bin = [], []
    for row in csv.DictReader(open(args.pairs_csv, encoding="utf-8")):
        s1, s2 = int(row["source_id1"]), int(row["source_id2"])
        for ridx in s1_map[s1]:
            if int(sid2[ridx]) == s2:
                ha_idx.append(ridx)
                ha_bin.append(row["bin_au"])
                break
    ha_idx, ha_bin = np.array(ha_idx), np.array(ha_bin)

    H, xe, ue, xm, um = load_kernel(args.k_g1_tr_npz)
    kd = (*precompute_u_profile(H, um), xm)

    print("[Sensitivity: Eq. (16) inflation & parallax correlation c]")
    for label, sel in [
        ("HA 500-1000", ha_idx[ha_bin == "500-1000"]),
        ("HA 1000-1500", ha_idx[ha_bin == "1000-1500"]),
        ("Q100 20-30k", m_Q100 & (sep >= 20000) & (sep < 30000)),
        ("Q100 30-50k", m_Q100 & (sep >= 30000) & (sep < 50000)),
    ]:
        r0 = eval_sample(eta[sel], b[sel], 1.0, kd, xe)
        ri = eval_sample(eta[sel], b[sel], rho_inf[sel], kd, xe)
        rp5 = eval_sample(eta[sel], b[sel], np.sqrt(1 - 2 * 0.5 * e1[sel] * e2[sel] / (e1[sel] ** 2 + e2[sel] ** 2)), kd, xe)
        rm2 = eval_sample(eta[sel], b[sel], np.sqrt(1 - 2 * (-0.2) * e1[sel] * e2[sel] / (e1[sel] ** 2 + e2[sel] ** 2)), kd, xe)
        dp0, dpi = r0["dP12"], ri["dP12"]
        print(
            f"  {label:13s} (N={len(eta[sel]):4d}): base={100*dp0:+.4f}%, "
            f"eq16={100*dpi:+.4f}% (med_rho={np.median(rho_inf[sel]):.3f}, rel={100*(dpi/dp0-1):+.1f}%), "
            f"c=+0.5={100*rp5['dP12']:+.4f}%, c=-0.2={100*rm2['dP12']:+.4f}%"
        )


if __name__ == "__main__":
    main()
