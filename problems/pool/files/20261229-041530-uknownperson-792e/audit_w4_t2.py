#!/usr/bin/env python3
"""Independent verification audit of Agrawal & McCloskey (NHESS 2024) / legacy-286fa6e394dd.

Passively reads nhess-24-3519-2024.xml and Zenodo 13884828 GroundMotionCalc.zip
(all 40 sim_IM*.nc via h5py, hypo_all.txt, pgzcal.txt, pgzsim.txt, notebook source).
Zero author code executed. No local paths hardcoded.
"""
import argparse
import io
import json
import math
import os
import re
import zipfile

import h5py
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    args = ap.parse_args()
    dd = args.data_dir

    print("=== 1. PRIMARY XML CHECK (Eqs. 3, 6, 7, 10, EQ13) ===")
    xml = open(os.path.join(dd, "nhess-24-3519-2024.xml"), encoding="utf-8", errors="replace").read()
    for eq in ("Ch1.E3", "Ch1.E6", "Ch1.E7", "Ch1.E10"):
        i = xml.find(f'id="{eq}"')
        if i >= 0:
            s = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml[i:i + 900]))
            print(f"  {eq}: {s[:200]}")

    print("\n=== 2. ANALYTICAL CHECKS: EQ. (3) & EQ. (6) ===")
    # Eq (3) defect: (1/(2*pi^2)) * int_0^{2pi} int_0^{pi} f(theta) dtheta dphi vs hemisphere (1/(2*pi)) * int_0^{2pi} int_0^{pi/2} f(theta) sin(theta) dtheta dphi
    th_f = np.linspace(0.0, math.pi, 20001)
    th_h = np.linspace(0.0, math.pi / 2.0, 10001)
    for name, fn in [("cos^2", lambda t: np.cos(t) ** 2),
                     ("sin^2", lambda t: np.sin(t) ** 2),
                     ("1+cos", lambda t: 1.0 + np.cos(t))]:
        eq3 = float(np.trapezoid(fn(th_f), th_f) / math.pi)  # 2*pi cancels with 2*pi^2 -> 1/pi
        hemi = float(np.trapezoid(fn(th_h) * np.sin(th_h), th_h))
        print(f"  Eq.(3) f={name}: printed={eq3:.6f} vs hemi={hemi:.6f} (bias={100*(eq3/hemi-1):+.2f}%)")

    # Eq (6) U / mean(ln U) non-invariance test (cm/s^2 vs mm/s^2 on U=0.2 m/s^2 -> 20 vs 200)
    U_cm = np.array([20.0, 10.0, 40.0])
    U_mm = U_cm * 10.0
    uhat_cm = U_cm / np.mean(np.log(U_cm))
    uhat_mm = U_mm / np.mean(np.log(U_mm))
    ratio_shift = (uhat_mm / uhat_cm)[0]
    print(f"  Eq.(6) unit shift (mm/s^2 vs cm/s^2) on [10,20,40]: U_hat ratio={ratio_shift:.4f}x (10x would be invariant)")
    # Compare with exponential geometric mean: exp(mean(ln U)) scales exactly by 10x -> ratio 1.0
    gm_ratio = ((U_mm / np.exp(np.mean(np.log(U_mm)))) / (U_cm / np.exp(np.mean(np.log(U_cm)))))[0]
    print(f"  Corrected exp(mean(ln U)) shift ratio={gm_ratio:.6f}x")

    print("\n=== 3. FULL 40-EVENT DATASET & NULL-MODEL AUDIT (GroundMotionCalc.zip) ===")
    z = zipfile.ZipFile(os.path.join(dd, "GroundMotionCalc.zip"))
    prefix = "himansh78-GroundMotionCalc-29fceaf/"
    hypo = np.loadtxt(io.BytesIO(z.read(prefix + "Data/hypo_all.txt")))
    pgcal = np.loadtxt(io.BytesIO(z.read(prefix + "Data/pgzcal.txt")))
    pgsim = np.loadtxt(io.BytesIO(z.read(prefix + "Data/pgzsim.txt")))
    print(f"  hypo shape={hypo.shape}, pgcal shape={pgcal.shape}, pgsim shape={pgsim.shape}")

    # Load all 40 sim_IM*.nc (first 10,000 receivers = Tomorrowville)
    n_ev = 40
    n_tv = 10000
    pgaz = np.zeros((n_ev, n_tv), dtype=np.float64)
    pgah = np.zeros((n_ev, n_tv), dtype=np.float64)
    tv_xyz = None
    for i in range(n_ev):
        with h5py.File(io.BytesIO(z.read(prefix + f"Data/nc_PGA/sim_IM{i}.nc")), "r") as f:
            if tv_xyz is None:
                tv_xyz = np.column_stack([f["x"][:n_tv], f["y"][:n_tv], f["z"][:n_tv]])
            px = np.array(f["pgax"][:n_tv], dtype=np.float64)
            py = np.array(f["pgay"][:n_tv], dtype=np.float64)
            pz = np.array(f["pgaz"][:n_tv], dtype=np.float64)
            pgah[i] = np.sqrt(px ** 2 + py ** 2) / math.sqrt(2.0)  # check geometric/RMS norm
            pgaz[i] = pz
    # Also compute geometric mean horizontal sqrt(pgax*pgay) or PGA_h = max(pgax,pgay)
    print(f"  Tomorrowville fraction PGA_z < 1 m/s^2: {100*np.mean(pgaz < 1.0):.2f}%")
    print(f"  Tomorrowville fraction PGA_h(rms) < 1 m/s^2: {100*np.mean(pgah < 1.0):.2f}%")

    # Note: pgcal/pgsim in Data/ are horizontal (pgah) or vertical (pgaz)? Check match!
    diff_z = float(np.max(np.abs(pgsim - pgaz)))
    print(f"  max|pgzsim - sim_IM.pgaz| = {diff_z:.3e}")

    # Log-space Pearson gamma: full Delta-A (pgcal) vs null model (PGA = 1 * LOO geometric mean A_j)
    ln_sim = np.log(pgsim)
    ln_cal = np.log(pgcal)
    ln_all_sum = ln_sim.sum(axis=0)
    # Null A_j = LOO geometric mean across other 39 events (scaled to 0 mean -> exp(mean(ln_sim_other)))
    # Note: per-event mean shift doesn't change Pearson gamma!
    gamma_full = np.zeros(n_ev)
    gamma_null = np.zeros(n_ev)
    frac_2x = np.zeros(n_ev)
    event_bias = np.zeros(n_ev)
    for i in range(n_ev):
        ln_aj_loo = (ln_all_sum - ln_sim[i]) / (n_ev - 1)
        gamma_full[i] = float(np.corrcoef(ln_sim[i], ln_cal[i])[0, 1])
        gamma_null[i] = float(np.corrcoef(ln_sim[i], ln_aj_loo)[0, 1])
        ratio = pgcal[i] / pgsim[i]
        frac_2x[i] = float(np.mean((ratio > 2.0) | (ratio < 0.5)))
        event_bias[i] = float(np.exp(np.mean(ln_cal[i] - ln_sim[i])))
    null_wins = int(np.sum(gamma_null >= gamma_full))
    print(f"  Vertical (pgzcal vs pgzsim): null >= full on {null_wins}/40 events | "
          f"mean gamma null={gamma_null.mean():.4f} vs full={gamma_full.mean():.4f} | "
          f"min null={gamma_null.min():.4f} vs full={gamma_full.min():.4f}")
    print(f"  Event bias exp(mean(ln(cal/sim))) range: [{event_bias.min():.3f}x, {event_bias.max():.3f}x]")
    print(f"  Events with >25% of Tomorrowville >2x error: {int(np.sum(frac_2x > 0.25))}/40")
    # Note 0-indexed vs 1-indexed EQ numbering (EQ34 -> idx 33 or 34)
    for eq_num in (7, 20, 34):
        idx = eq_num - 1
        print(f"    EQ{eq_num} (idx {idx}): gamma_full={gamma_full[idx]:.4f} gamma_null={gamma_null[idx]:.4f} "
              f"frac>2x={100*frac_2x[idx]:.1f}% max_ratio={np.max(np.maximum(pgcal[idx]/pgsim[idx], pgsim[idx]/pgcal[idx])):.2f}x")

    # Also check ln(A_j) range across all 40 events (zero-meaned per event, using horizontal gm or pgaz)
    ln_z_rel = ln_sim - ln_sim.mean(axis=1, keepdims=True)
    ln_aj_z = ln_z_rel.mean(axis=0)
    print(f"  ln(A_j) vertical (all 40 zero-meaned): [{ln_aj_z.min():.3f}, {ln_aj_z.max():.3f}] (span {ln_aj_z.max()-ln_aj_z.min():.3f})")
    ln_h = np.log(pgah)
    ln_h_rel = ln_h - ln_h.mean(axis=1, keepdims=True)
    ln_aj_h = ln_h_rel.mean(axis=0)
    print(f"  ln(A_j) horiz-rms (all 40 zero-meaned): [{ln_aj_h.min():.3f}, {ln_aj_h.max():.3f}] (span {ln_aj_h.max()-ln_aj_h.min():.3f})")

    # EQ13 distance bounds (idx 12 vs 13)
    for idx in (12, 13):
        d2 = np.sqrt((tv_xyz[:, 0] - hypo[idx, 0]) ** 2 + (tv_xyz[:, 1] - hypo[idx, 1]) ** 2) / 1000.0
        d3 = np.sqrt((tv_xyz[:, 0] - hypo[idx, 0]) ** 2 + (tv_xyz[:, 1] - hypo[idx, 1]) ** 2 + (tv_xyz[:, 2] - hypo[idx, 2]) ** 2) / 1000.0
        print(f"  hypo[{idx}] dist km: epi=[{d2.min():.2f}, {d2.max():.2f}] (mid={0.5*(d2.min()+d2.max()):.2f}), "
              f"hypo=[{d3.min():.2f}, {d3.max():.2f}] (mid={0.5*(d3.min()+d3.max()):.2f})")
    # Check max 2D vs 3D distortion across all 40 events
    max_distort = 0.0
    max_info = None
    for idx in range(n_ev):
        d2 = np.sqrt((tv_xyz[:, 0] - hypo[idx, 0]) ** 2 + (tv_xyz[:, 1] - hypo[idx, 1]) ** 2) / 1000.0
        d3 = np.sqrt((tv_xyz[:, 0] - hypo[idx, 0]) ** 2 + (tv_xyz[:, 1] - hypo[idx, 1]) ** 2 + (tv_xyz[:, 2] - hypo[idx, 2]) ** 2) / 1000.0
        r = d3 / np.maximum(d2, 1e-12)
        if r.max() > max_distort:
            max_distort = float(r.max())
            j = int(np.argmax(r))
            max_info = (idx + 1, float(d2[j]), float(d3[j]), max_distort)
    print(f"  Max 3D/2D distance ratio across 40 events: EQ{max_info[0]} d2={max_info[1]:.2f}km d3={max_info[2]:.2f}km ratio={max_info[3]:.2f}x")

    # Notebook Cell 15 check
    nb = json.loads(z.read(prefix + "PGA_calc_vs_sim.ipynb"))
    print("  Notebook Cell 15 gmpe def:", "".join(nb["cells"][15]["source"]).splitlines()[1].strip(), "->",
          "".join(nb["cells"][15]["source"]).splitlines()[2].strip())

    print("\n=== 4. SUPPLEMENT ARITHMETIC CHECKS ===")
    # Brocher (2005) Eq 9 coefficients scaled by 1000 with Vs=1800 m/s
    vs = 1800.0
    vp_bug = 940.9 + 2094.7 * vs - 820.6 * vs**2 + 268.3 * vs**3 - 25.1 * vs**4
    print(f"  Brocher Eq.9 (x1000, Vs=1800 m/s): Vp={vp_bug:.3e} m/s ({vp_bug/2.99792458e8:.2e} c)")
    # Gardner double corruption (0.00174 * Vp)^0.025 vs 1.74 * (Vp/1000)^0.25
    for vp in (500.0, 2000.0, 3500.0):
        rho_bug = (0.00174 * vp) ** 0.025
        rho_ok = 1.74 * (vp / 1000.0) ** 0.25
        print(f"  Gardner Vp={vp:.0f} m/s: bug={rho_bug:.3f} vs ok={rho_ok:.3f} ({100*(rho_bug/rho_ok-1):+.1f}%)")
    f1d = 250.0 / (4.0 * 500.0)
    print(f"  Sect. S1: f_1D={f1d:.4f} Hz (printed 0.075: {100*(0.075/f1d-1):+.1f}%), f_2D={2.5*f1d:.4f} Hz (T={1/(2.5*f1d):.2f} s)")


if __name__ == "__main__":
    main()
