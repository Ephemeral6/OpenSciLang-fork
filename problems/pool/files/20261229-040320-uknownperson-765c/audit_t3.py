#!/usr/bin/env python3
"""Independent verification audit of Gardner et al. (GMD 2023) / legacy-e2017c44dce9.

Reads ISSM v4.21 source tarball, GEMB-MATLAB v0.1 zip, Copernicus XMLs
(gmd-16-2277-2023.xml, tc-13-469-2019.xml), and Zenodo 7430469 .mat files.
Strictly read-only; no author code is compiled or executed. No local paths hardcoded.
"""
import argparse
import math
import os
import re
import tarfile
import zipfile

import numpy as np
from scipy.io import loadmat


def mo_flux_ratio_stable(Ri, b1, Vz=10.0, Tz=2.0, z0=1e-4, zT=1e-4):
    a1, c1, d1 = 1.0, 5.0, 0.35
    zL = Ri / (1.0 - 5.0 * Ri) if Ri < 0.2 else Ri
    zLM = max(zL / Vz * z0, 1e-3)
    zLT = max(zL / Tz * zT, 1e-3)
    PhiMz = -(a1 * zL + b1 * (zL - c1 / d1) * math.exp(-d1 * zL) + b1 * c1 / d1)
    PhiHz = -((1.0 + 2.0 * a1 * zL / 3.0) ** 1.5 + b1 * (zL - c1 / d1) * math.exp(-d1 * zL) + b1 * c1 / d1 - 1.0)
    PhiMz0 = -(a1 * zLM + b1 * (zLM - c1 / d1) * math.exp(-d1 * zLM) + b1 * c1 / d1)
    PhiHzT = -((1.0 + 2.0 * a1 * zLT / 3.0) ** 1.5 + b1 * (zLT - c1 / d1) * math.exp(-d1 * zLT) + b1 * c1 / d1 - 1.0)
    coefM = 1.0 - (PhiMz - PhiMz0) / math.log(Vz / z0)
    coefH = 1.0 - (PhiHz - PhiHzT) / math.log(Tz / zT)
    return 1.0 / (coefM * coefH)


def mo_flux_ratio_unstable(Ri, buggy=True, Vz=10.0, Tz=2.0, z0=1e-4, zT=1e-4):
    zL = Ri / 1.5
    if buggy:
        xm = (1.0 - 19.0 * zL) ** (-0.25)
        xh = 0.95 * (1.0 - 11.6 * zL) ** (-0.5)
    else:
        xm = (1.0 - 19.0 * zL) ** 0.25
        xh = (1.0 - 11.6 * zL) ** 0.5
    PhiMz = 2.0 * math.log((1.0 + xm) / 2.0) + math.log((1.0 + xm ** 2) / 2.0) - 2.0 * math.atan(xm) + math.pi / 2.0
    PhiHz = 2.0 * math.log((1.0 + xh ** 2) / 2.0)
    coefM = 1.0 - PhiMz / math.log(Vz / z0)
    coefH = 1.0 - PhiHz / math.log(Tz / zT)
    return 1.0 / (coefM * coefH), PhiMz, PhiHz


def rmse(a, b):
    a = np.ravel(np.asarray(a, dtype=np.float64))
    b = np.ravel(np.asarray(b, dtype=np.float64))
    m = np.isfinite(a) & np.isfinite(b)
    return int(m.sum()), float(np.sqrt(np.mean((a[m] - b[m]) ** 2)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    args = ap.parse_args()
    dd = args.data_dir

    print("=== 1. ISSM v4.21 & GEMB-MATLAB SOURCE LINE VERIFICATION ===")
    with tarfile.open(os.path.join(dd, "ISSM_v421_src.tar.gz"), "r:gz") as tf:
        gemb = tf.extractfile("src/c/modules/SurfaceMassBalancex/Gembx.cpp").read().decode("utf-8", "replace").splitlines()
        elem = tf.extractfile("src/c/classes/Elements/Element.cpp").read().decode("utf-8", "replace").splitlines()
        matice = tf.extractfile("src/m/classes/matice.m").read().decode("utf-8", "replace").splitlines()
        smbg = tf.extractfile("src/m/classes/SMBgemb.m").read().decode("utf-8", "replace").splitlines()
    for lbl, arr, ln in [
        ("Gembx.cpp", gemb, 224), ("Gembx.cpp", gemb, 242),
        ("Gembx.cpp", gemb, 925), ("Gembx.cpp", gemb, 926),
        ("Gembx.cpp", gemb, 979), ("Gembx.cpp", gemb, 1048),
        ("Gembx.cpp", gemb, 1064), ("Gembx.cpp", gemb, 1067),
        ("Gembx.cpp", gemb, 1093), ("Gembx.cpp", gemb, 1096),
        ("Gembx.cpp", gemb, 1123), ("Gembx.cpp", gemb, 2167),
        ("Gembx.cpp", gemb, 2391), ("Element.cpp", elem, 4411),
        ("Element.cpp", elem, 4486), ("matice.m", matice, 55),
        ("SMBgemb.m", smbg, 84), ("SMBgemb.m", smbg, 85), ("SMBgemb.m", smbg, 86),
    ]:
        print(f"  {lbl}:{ln}: {arr[ln-1].strip()}")

    with zipfile.ZipFile(os.path.join(dd, "GEMB-v0.1.zip")) as z:
        tf_lines = z.read("alex-s-gardner-GEMB-4323f54/GEMB_0.21/turbulentFlux.m").decode("utf-8", "replace").splitlines()
        print(f"  turbulentFlux.m:55: {tf_lines[54].strip()}")

    print("\n=== 2. C1: MONIN-OBUKHOV QUANTITATIVE CHECKS ===")
    for ri in (0.05, 0.10, 0.15, 0.19):
        f_bug = mo_flux_ratio_stable(ri, 0.0)
        f_fix = mo_flux_ratio_stable(ri, 2.0 / 3.0)
        print(f"  Stable Ri={ri:.2f}: flux_bug={f_bug:.4f} vs flux_fix={f_fix:.4f} (inflation={100*(f_bug/f_fix-1):+.2f}%)")
    # Jump at Ri = 0.2 (Ttol ~ 1e-10)
    zL_left = (0.2 - 1e-10) / (1.0 - 5.0 * (0.2 - 1e-10))
    zL_right = 0.2
    print(f"  z/L collapse at Ri=0.2 (Ttol=1e-10): left={zL_left:.3e} vs right={zL_right:.3f} (ratio={zL_left/zL_right:.3e}x)")
    # Wait: check Ttol definition in Gembx.cpp!
    ttol_hits = [f"L{i+1}: {l.strip()}" for i, l in enumerate(gemb) if "Ttol" in l and ("=" in l or "const" in l)][:3]
    print("  Gembx Ttol:", ttol_hits)
    _, pm0, ph0 = mo_flux_ratio_unstable(0.0, buggy=True)
    print(f"  Unstable neutral jump Ri=0: PhiMz(0)={pm0:.6f}, PhiHz(0)={ph0:.6f}")
    for ri in (-0.05, -0.1, -0.3, -0.5, -1.0):
        fb, _, _ = mo_flux_ratio_unstable(ri, buggy=True)
        ff, _, _ = mo_flux_ratio_unstable(ri, buggy=False)
        print(f"  Unstable Ri={ri:+.2f}: flux_bug={fb:.4f} vs flux_fix={ff:.4f} (err={100*(fb/ff-1):+.2f}%)")

    print("\n=== 3. C2: SmbFAC /1000 ERROR & POROSITY ALGEBRA ===")
    print(f"  fac/1000 vs fac/910: {910/1000:.4f} ({100*(910/1000-1):+.2f}%)")
    print(f"  fac/1000 vs fac/917: {917/1000:.4f} ({100*(917/1000-1):+.2f}%)")
    rho_crit = 917.0 * 0.0076 / (7.0 / 910.0 + 0.0076)
    print(f"  (7/910)*rho/(917-rho) > 0.76% for rho > {rho_crit:.2f} kg/m3")
    for rho in (650.0, 700.0, 830.0):
        err_910_917 = (7.0 / 910.0) * rho / (917.0 - rho)
        comp = 1.0 - (1.0 - 0.09) * (1.0 - err_910_917)
        # Check exact ratio (fac/1000 at 910) / (fac/917 at 917) = (910-rho)/(1000) / ((917-rho)/917)
        print(f"    rho={rho:.0f}: 910-vs-917={100*err_910_917:.2f}%, compounded={100*comp:.2f}%")

    ant = loadmat(os.path.join(dd, "GEMBvRACMO_plots_Antarctica_final_5cm.mat"))
    f_g = np.ravel(ant["FAC_2015_gemb"]).astype(np.float64)
    f_r = np.ravel(ant["FAC_2015_racmo"]).astype(np.float64)
    m = np.isfinite(f_g) & np.isfinite(f_r) & (f_r > 0)
    print(f"  Antarctic FAC_2015 (n={int(m.sum())}): mean(gemb/racmo)={np.mean(f_g[m])/np.mean(f_r[m]):.4f}, "
          f"sum(gemb)/sum(racmo)={np.sum(f_g[m])/np.sum(f_r[m]):.4f}")
    # dFAC RMA (1979-2008)
    tg = np.ravel(ant["time_gemb"]).astype(np.float64)
    tr = np.ravel(ant["time_racmo_fac"]).astype(np.float64)
    dg = np.ravel(ant["dFAC_gemb"]).astype(np.float64)
    dr = np.ravel(ant["dFAC_racmo"]).astype(np.float64)
    print(f"  dFAC shapes: gemb={dg.shape} (t={tg[0]:.1f}..{tg[-1]:.1f}), racmo={dr.shape} (t={tr[0]:.1f}..{tr[-1]:.1f})")

    print("\n=== 4. C3-C5: EXNER, ARRHENIUS, COMPACTION, EMISSIVITY, PASSING CONTROLS ===")
    for lbl, p in [("Summit~670hPa", 67000.0), ("EastAnt~570hPa", 57000.0)]:
        print(f"  Exner (1e5/p)^0.286 at {lbl}: {(1e5/p)**0.286:.4f} ({100*((1e5/p)**0.286-1):+.2f}%)")
    print(f"  denIdx=3 missing g & s^-1 vs yr^-1 slowdown: {9.81*365*86400:.3e}x")
    print(f"  denIdx=4 zero crossing: T={139.21/0.542:.2f} K; denIdx=5 zero crossing: T={76.138/0.28965:.2f} K")
    print(f"  Rain c_w/c_i ratio (4184/2097): {4184/2097:.3f}x")
    sigma = 5.670374419e-8
    for T in (220.0, 250.0, 273.15):
        print(f"  Emissivity 1.0 vs 0.97 at {T:.2f} K: dLW={0.03*sigma*T**4:+.2f} W m^-2")

    # Passing control: Fig. 4 core calibration RMSEs
    cores = loadmat(os.path.join(dd, "GEMB_cores_calibrated_depths.mat"))
    print("  Fig. 4 Core Calibration RMSEs:")
    for reg, d in [("Ant", "550"), ("Ant", "830"), ("Green", "550"), ("Green", "830")]:
        zobs = cores[f"Zcores_{reg}_{d}"]
        n_pre, r_pre = rmse(zobs, cores[f"Zgemb_pre_{reg}_{d}"])
        n_post, r_post = rmse(zobs, cores[f"Zgemb_post_{reg}_{d}"])
        print(f"    {reg} {d} (n={n_pre}): pre={r_pre:.3f} m, post={r_post:.3f} m")

    # Passing control: Summit Station bias (keys check)
    summ = loadmat(os.path.join(dd, "GEMB_final_SummitStationProfile.mat"))
    for k in ("T_Obs", "T_Sturm", "T_Calonne"):
        arr = np.asarray(summ[k], dtype=np.float64)
        print(f"  Summit {k}: shape={arr.shape} mean={np.nanmean(arr):.2f}")
    print(f"  Summit mean(Sturm-Obs)={np.nanmean(summ['T_Sturm']-summ['T_Obs']):+.3f} K, "
          f"mean(Calonne-Obs)={np.nanmean(summ['T_Calonne']-summ['T_Obs']):+.3f} K")

    # XML checks
    print("\n=== 5. XML PASSAGES CHECK ===")
    xml = open(os.path.join(dd, "gmd-16-2277-2023.xml"), encoding="utf-8", errors="replace").read()
    for pat in ("0.76", "0.97", "Ch1.E7", "Ch1.E8"):
        i = xml.find(pat)
        if i >= 0:
            s = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml[max(0, i-60):i+260]))
            print(f"  gmd XML '{pat}': {s[:180]}")
    zxml = open(os.path.join(dd, "tc-13-469-2019.xml"), encoding="utf-8", errors="replace").read()
    print(f"  Zolles 2019 XML 'rain' hits={len(re.findall(r'rain', zxml, re.I))}, 'Q_P' hits={len(re.findall(r'Q</mi><mi[^>]*>P', zxml))}")


if __name__ == "__main__":
    main()
