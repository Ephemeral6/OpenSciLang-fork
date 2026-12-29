"""Independent verification of legacy-331de3bfa620:
Keshtgar et al. (2024), Atmos. Chem. Phys. 24, 4751-4769
(DOI: 10.5194/acp-24-4751-2024) and Zenodo archive 10.5281/zenodo.10807815.

Read-only inspection of Copernicus JATS XML, Zenodo figure9/10/11.nc,
and code.zip scripts/notebooks. Never executes author code.
"""
import hashlib
import json
import math
import os
import re
import sys
import zipfile
import h5py
import numpy as np


def strip_tags(s):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def run(data_dir):
    print("=== 0. FILE SHA-256 ===")
    for fn in sorted(os.listdir(data_dir)):
        p = os.path.join(data_dir, fn)
        if os.path.isfile(p):
            h = hashlib.sha256(open(p, "rb").read()).hexdigest()
            print(f"  {fn}: {os.path.getsize(p)} bytes sha256={h}")

    # 1. Inspect figure10.nc & figure11.nc variables & rho orientation
    print("\n=== 1. RHO ORIENTATION & MASS-WEIGHT REVERSAL (dp[::-1] vs rho*dz) ===")
    f9 = h5py.File(os.path.join(data_dir, "figure9.nc"), "r")
    f10 = h5py.File(os.path.join(data_dir, "figure10.nc"), "r")
    f11 = h5py.File(os.path.join(data_dir, "figure11.nc"), "r")
    z_mc = np.array(f9["z_mc"][:], dtype=np.float64)
    print(f"  z_mc (len={len(z_mc)}): z[0]={z_mc[0]:.4f} km, z[27]={z_mc[27]:.4f}, z[28]={z_mc[28]:.4f}, z[91]={z_mc[91]:.4f}, z[-1]={z_mc[-1]:.4f} km")
    print(f"  figure10 keys count={len(f10.keys())}, figure11 keys count={len(f11.keys())}")
    # Check sample keys in figure11
    print("  figure11 keys sample:", sorted(f11.keys())[:20])
    print("  figure11 dom01 keys:", [k for k in sorted(f11.keys()) if "dom01" in k][:20])

    # Recover half-level zout from offlineRT/solar_clear_sky/input_run.sh if present
    zf = zipfile.ZipFile(os.path.join(data_dir, "code.zip"))
    inp_sh = zf.read("keshtgar-etal-2024-cyclone-crh-uncertainties-main/offlineRT/solar_clear_sky/input_run.sh").decode("utf-8", errors="replace")
    m_zout = re.search(r"zout\s+([0-9.\s]+)", inp_sh)
    zout_vals = None
    if m_zout:
        toks = [float(t) for t in m_zout.group(1).split()][:141]
        zout_vals = np.array(toks, dtype=np.float64)
        print(f"  zout (first 141) in solar_clear_sky/input_run.sh: min={zout_vals.min():.4f}, max={zout_vals.max():.4f}")
        zout_asc = np.sort(zout_vals)
        dz = np.diff(zout_asc) * 1000.0
        z_mid = 0.5 * (zout_asc[:-1] + zout_asc[1:])
        max_mid_err = np.max(np.abs(z_mid - z_mc)) * 1000.0
        print(f"  max |z_mid - z_mc| = {max_mid_err:.4f} m")
    else:
        dz = None

    if dz is None:
        # Fallback: compute interfaces from z_mc
        edges = np.zeros(len(z_mc) + 1)
        edges[1:-1] = 0.5 * (z_mc[:-1] + z_mc[1:])
        edges[0] = 0.0
        edges[-1] = z_mc[-1] + 0.5 * (z_mc[-1] - z_mc[-2])
        dz = np.diff(edges) * 1000.0
        print("  (Using reconstructed mid-point edges for dz)")

    def dp_buggy(rho):
        dp = np.zeros(140)
        dp[1:-1] = rho[2:] - rho[:-2]
        dp[0] = rho[1] - rho[0]
        dp[-1] = rho[-1] - rho[-2]
        return dp[::-1]

    bins = [(0, 28, "0-2"), (28, 45, "2-4"), (45, 59, "4-6"), (59, 71, "6-8"), (71, 82, "8-10"), (82, 92, "10-12")]
    for dom in ["dom01", "dom02", "dom03", "dom04"]:
        rho = np.array(f11[f"rho_mean_icon_{dom}"][:], dtype=np.float64)
        w_bug = dp_buggy(rho)
        w_true = rho * dz
        w_bug_012 = w_bug[:92] / np.sum(w_bug[:92])
        w_true_012 = w_true[:92] / np.sum(w_true[:92])
        b02_bug = np.sum(w_bug_012[0:28]) * 100
        b02_true = np.sum(w_true_012[0:28]) * 100
        b1012_bug = np.sum(w_bug_012[82:92]) * 100
        b1012_true = np.sum(w_true_012[82:92]) * 100
        print(f"  {dom}: rho[0]={rho[0]:.4f}, rho[-1]={rho[-1]:.4f} | "
              f"0-2km: bug={b02_bug:.2f}% vs true={b02_true:.2f}% (ratio={b02_bug/b02_true:.3f}x) | "
              f"10-12km: bug={b1012_bug:.2f}% vs true={b1012_true:.2f}% (ratio={b1012_bug/b1012_true:.3f}x)")

    # Check Fig. 12 dominance reversals (using figure11.nc! Check res1/res2 axes)
    print("\n=== 2. FIG. 12 MASS-WEIGHTED AVERAGES (BUGGY dp[::-1] vs TRUE rho*dz) ===")
    res1 = np.array(f11["res1"][:], dtype=np.float64)
    res2 = np.array(f11["res2"][:], dtype=np.float64)
    print(f"  res1={res1}, res2={res2}")
    print(f"  dom03_vo_lw_error shape={f11['dom03_vo_lw_error'].shape}" if "dom03_vo_lw_error" in f11 else "  checking var names...")
    # Print actual error var names containing ic, vo, hg
    err_vars = sorted([k for k in f11.keys() if "error" in k])
    print(f"  total error vars in figure11.nc: {len(err_vars)}, sample: {err_vars[:12]}")

    def wm(arr, w, i, j):
        return float(np.sum(arr[i:j] * w[i:j]) / np.sum(w[i:j]))

    # Check Fig. 12c: dom03 @ 500 km (check which index in res1 or res2 is 500 and 100!)
    # Usually res1 has [100, 500] or [0.5, 1, 2, 5, 10, 50, 100, 500] etc.
    # Check Fig. 12c (dom03 @ 500 km) and Fig. 12b (dom02 @ 100 km)
    for dom, target_res in [("dom03", 500.0), ("dom02", 100.0)]:
        rho = np.array(f11[f"rho_mean_icon_{dom}"][:], dtype=np.float64)
        wb, wt = dp_buggy(rho), rho * dz
        print(f"  --- {dom} @ {target_res:.0f} km (0..92, nt) ---")
        for src in ["vo", "ic", "hg", "3d"]:
            vn = f"{dom}_{src}_nt_error"
            if vn in f11:
                a = np.array(f11[vn][:], dtype=np.float64)
                rarr = res1 if a.shape[0] == len(res1) else res2
                ri = int(np.where(rarr == target_res)[0][0])
                print(f"    {vn} (res={rarr[ri]:.0f}): bug={wm(a[ri], wb, 0, 92):.4f}, true={wm(a[ri], wt, 0, 92):.4f}")

    # Check Fig. 10 dom04 2-4 km vo bias
    rho4 = np.array(f11["rho_mean_icon_dom04"][:], dtype=np.float64)
    wb4, wt4 = dp_buggy(rho4), rho4 * dz
    if "lwcrh_mean_lem_dom04" in f10 and "lwcrh_mean_nwp_dom04" in f10:
        d_lw4 = np.abs(np.array(f10["lwcrh_mean_lem_dom04"][:]) - np.array(f10["lwcrh_mean_nwp_dom04"][:]))
        d_sw4 = np.abs(np.array(f10["swcrh_mean_lem_dom04"][:]) - np.array(f10["swcrh_mean_nwp_dom04"][:]))
        d_nt4 = np.abs((np.array(f10["lwcrh_mean_lem_dom04"][:]) + np.array(f10["swcrh_mean_lem_dom04"][:])) -
                       (np.array(f10["lwcrh_mean_nwp_dom04"][:]) + np.array(f10["swcrh_mean_nwp_dom04"][:])))
        print(f"  Fig10 dom04 2-4km nt vo: bug={wm(d_nt4, wb4, 28, 45):.5f}, true={wm(d_nt4, wt4, 28, 45):.5f}, rel={(wm(d_nt4, wb4, 28, 45)/wm(d_nt4, wt4, 28, 45)-1)*100:+.2f}%")
    for band in ["lw", "sw", "nt"]:
        vn = f"dom04_vo_{band}_error"
        if vn in f11:
            a = np.array(f11[vn][0], dtype=np.float64)
            vb, vt = wm(a, wb4, 28, 45), wm(a, wt4, 28, 45)
            print(f"  Fig11 dom04 2-4km {band} vo: bug={vb:.5f}, true={vt:.5f}, rel={(vb/vt-1)*100:+.2f}%")

    # Check Fig. 12d 5->10 km upward jump in figure11.nc (dom04 hg, vo)
    print("\n=== 3. FIG. 12d JENSEN-VIOLATING 5->10 km UPWARD JUMP ===")
    for vn in ["dom04_hg_nt_error", "dom04_vo_nt_error", "dom04_hg_lw_error", "dom04_vo_lw_error"]:
        if vn in f11:
            a = np.array(f11[vn][:], dtype=np.float64)
            rarr = res1 if a.shape[0] == len(res1) else res2
            i5 = int(np.where(rarr == 5.0)[0][0])
            i10 = int(np.where(rarr == 10.0)[0][0])
            b5, b10 = wm(a[i5], wb4, 0, 92), wm(a[i10], wb4, 0, 92)
            t5, t10 = wm(a[i5], wt4, 0, 92), wm(a[i10], wt4, 0, 92)
            print(f"  {vn}: 5km->10km bug={b5:.5f}->{b10:.5f} ({(b10/b5-1)*100:+.2f}%), true={t5:.5f}->{t10:.5f} ({(t10/t5-1)*100:+.2f}%)")

    # 4. Check Eq. (4) vs Eq. (2) on figure10.nc vs figure11.nc for dom01
    print("\n=== 4. EQ.(4) vs EQ.(2) ON figure10.nc & figure11.nc (dom01 0-2 km) ===")
    f10_dom01 = [k for k in sorted(f10.keys()) if "dom01" in k]
    print("  figure10 dom01 keys:", f10_dom01)
    # Check 3D net CRH sign flips across 9 snapshots
    if "lwcrh_smean_mystic_dom01" in f10:
        lw_3d = np.array(f10["lwcrh_smean_mystic_dom01"][:], dtype=np.float64)
        lw_ica = np.array(f10["lwcrh_smean_mystic_ica_dom01"][:], dtype=np.float64)
        sw_3d = np.array(f10["swcrh_smean_mystic_dom01"][:], dtype=np.float64)
        sw_ica = np.array(f10["swcrh_smean_mystic_ica_dom01"][:], dtype=np.float64)
        d_nt = (lw_3d - lw_ica) + (sw_3d - sw_ica)
        d_lw = lw_3d - lw_ica
        print(f"  d_nt shape={d_nt.shape}")
        if d_nt.ndim == 2:
            # Determine which axis is 140
            if d_nt.shape[1] == 140:
                snaps, levs = d_nt.shape
                flips = [k for k in range(28) if np.min(d_nt[:, k]) < 0 < np.max(d_nt[:, k])]
                eq2 = np.abs(np.mean(d_nt, axis=0))
                eq4 = np.mean(np.abs(d_nt), axis=0)
            else:
                levs, snaps = d_nt.shape
                flips = [k for k in range(28) if np.min(d_nt[k, :]) < 0 < np.max(d_nt[k, :])]
                eq2 = np.abs(np.mean(d_nt, axis=1))
                eq4 = np.mean(np.abs(d_nt), axis=1)
            rho1 = np.array(f11["rho_mean_icon_dom01"][:], dtype=np.float64)
            wb1 = dp_buggy(rho1)
            wt1 = rho1 * dz
            print(f"  dom01 3D net sign-flipping levels in 0-2 km (k<28): {len(flips)}/28 -> {flips}")
            print(f"  fig10 dom01 3D net (bug dp): Eq2={wm(eq2,wb1,0,28):.5f}, Eq4={wm(eq4,wb1,0,28):.5f}, ratio={wm(eq4,wb1,0,28)/wm(eq2,wb1,0,28):.3f}x")
            print(f"  fig10 dom01 3D net (true dz): Eq2={wm(eq2,wt1,0,28):.5f}, Eq4={wm(eq4,wt1,0,28):.5f}, ratio={wm(eq4,wt1,0,28)/wm(eq2,wt1,0,28):.3f}x")
            if "dom01_3d_nt_error" in f11:
                a11 = np.array(f11["dom01_3d_nt_error"][:], dtype=np.float64)
                print(f"  fig11 dom01_3d_nt_error[-1] (bug dp)={wm(a11[-1],wb1,0,28):.5f}, (true dz)={wm(a11[-1],wt1,0,28):.5f}, true ratio vs fig10 Eq2={wm(a11[-1],wt1,0,28)/wm(eq2,wt1,0,28):.3f}x")
            # Also check dom01 vo LW untrimmed vs trimmed (lem - nwpfr!)
            if "lwcrh_mean_lem_dom01" in f10 and "lwcrh_mean_nwpfr_dom01" in f10 and "dom01_vo_lw_error" in f11:
                vo10 = np.abs(np.array(f10["lwcrh_mean_lem_dom01"][:]) - np.array(f10["lwcrh_mean_nwpfr_dom01"][:]))
                vo11 = np.array(f11["dom01_vo_lw_error"][-1], dtype=np.float64)
                print(f"  dom01 vo LW @500km (true dz): fig10(Eq2)={wm(vo10, wt1, 0, 28):.5f}, fig11={wm(vo11, wt1, 0, 28):.5f}, fig11/fig10={wm(vo11, wt1, 0, 28)/wm(vo10, wt1, 0, 28):.4f}x")
                print(f"  dom01 vo LW @500km (bug dp):  fig10(Eq2)={wm(vo10, wb1, 0, 28):.5f}, fig11={wm(vo11, wb1, 0, 28):.5f}, fig11/fig10={wm(vo11, wb1, 0, 28)/wm(vo10, wb1, 0, 28):.4f}x")

    # 5. Read-only code audit from code.zip
    print("\n=== 5. READ-ONLY CODE & XML AUDIT ===")
    # 5a. Fig 9 ylim([0,9])
    nb9 = json.loads(zf.read("keshtgar-etal-2024-cyclone-crh-uncertainties-main/plots4paper/figure9.ipynb").decode("utf-8"))
    for ci, c in enumerate(nb9["cells"]):
        src = "".join(c.get("source", []))
        if "set_ylim([0,9])" in src or "ylim" in src:
            for ln in src.splitlines():
                if "ylim" in ln or "yticklabels" in ln:
                    print(f"  figure9.ipynb cell {ci}: {ln.strip()}")

    # Check dom03 LW peak in figure9.nc
    lw3_lem = np.array(f9["lwcrh_mean_lem_dom03"][:], dtype=np.float64)
    k_pk = int(np.argmax(lw3_lem[:92]))
    k_min = int(np.argmin(lw3_lem[:92]))
    print(f"  figure9.nc dom03 lw_lem: max={lw3_lem[k_pk]:.4f} @ z={z_mc[k_pk]:.3f} km (k={k_pk}), min={lw3_lem[k_min]:.4f} @ z={z_mc[k_min]:.3f} km (k={k_min})")
    print(f"  0-9 km inside 0-12 km stretch: 12/9={12/9:.4f}x (+{(12/9-1)*100:.1f}%), {z_mc[k_min]:.3f}*4/3={z_mc[k_min]*4/3:.3f} km")

    # 5b. Check mc_photons in MYSTIC scripts & ACP XML
    xml = open(os.path.join(data_dir, "acp-24-4751-2024.xml"), encoding="utf-8").read()
    plain = strip_tags(xml)
    for kw in ["7.2", "5000", "photons", "mixing_ratio"]:
        for m in re.finditer(re.escape(kw), plain):
            s = max(0, m.start() - 50)
            print(f"  XML[{kw}]: {plain[s:m.end()+90]}")
            break
    for n in sorted(zf.namelist()):
        if "step1_makeInpFiles.sh" in n:
            txt = zf.read(n).decode("utf-8", errors="replace")
            hits = re.findall(r"mc_photons\s+\S+", txt)
            if hits:
                print(f"  {n.split('/',1)[1]}: {hits[:2]}")

    # 5c. Check mixing_ratio commented out in offlineRT/*.sh templates
    sh_files = [n for n in sorted(zf.namelist()) if n.startswith("keshtgar-etal-2024-cyclone-crh-uncertainties-main/offlineRT/") and n.endswith(".sh")]
    mr_commented = 0
    mr_active = 0
    for n in sh_files:
        txt = zf.read(n).decode("utf-8", errors="replace")
        for ln in txt.splitlines():
            if "mixing_ratio" in ln:
                if ln.lstrip().startswith("#"):
                    mr_commented += 1
                else:
                    mr_active += 1
    # Check MYSTIC photons per column (420x343 = 144,060)
    print(f"  MYSTIC photons/col: 7.2e7/144060 = {7.2e7/(420*343):.1f} vs 10*7.25e7/144060 = {10*7.25e7/(420*343):.1f}")
    # Check O2% and CO2 ppmv at 25.44 km using mean rho[-1] (dom01..04)
    o2_n = (0.295 / 5.3135241466744e-26) * 1e-6  # cm^-3
    co2_n = (647e-6 / 7.308197238577473e-26) * 1e-6  # cm^-3
    rho_top = float(np.mean([f11[f"rho_mean_icon_dom0{i}"][-1] for i in range(1, 5)]))
    m_air = 28.9647e-3 / 6.02214076e23
    n_air_top = (rho_top / m_air) * 1e-6  # cm^-3
    print(f"  Constant surface O2/CO2 @ 25.44 km (mean rho_top={rho_top:.4f} kg/m3): O2={o2_n/n_air_top*100:.1f}%, CO2={co2_n/n_air_top*1e6:.0f} ppmv")
    # Also check mixing_ratio lines inside exact input_run.sh templates (10 files)
    tpls = [n for n in sorted(zf.namelist()) if n.startswith("keshtgar-etal-2024-cyclone-crh-uncertainties-main/offlineRT/") and n.endswith(".sh") and ("input_run.sh" in n or "step1_makeInpFiles.sh" in n)]
    print(f"  offlineRT run/template .sh count={len(tpls)}")
    for n in tpls[:12]:
        txt = zf.read(n).decode("utf-8", errors="replace")
        mrs = [ln.strip() for ln in txt.splitlines() if "mixing_ratio" in ln]
        if mrs:
            print(f"    {n.split('/',2)[2]}: {len(mrs)} lines, commented={sum(1 for l in mrs if l.startswith('#'))}")
    # Check 41x33 box area vs 1x1 deg / 360x286 or 420x343
    print(f"  Tile area ratio (420*343)/(41*33) vs true 1x1 deg: sqrt(1.22*1.22)={1.22:.2f}")
    # Wait: check exact NWP grid geometry from convert script (1.22x1.22 deg -> 41x33 vs 1x1 deg)
    km_lat = 111.32
    km_lon_45 = 111.32 * math.cos(math.radians(45.0))
    print(f"  41x33 on 1.22x1.22 deg @45N: box_area={(1.22*km_lon_45/41)*(1.22*km_lat/33):.3f} km^2 (sqrt={math.sqrt((1.22*km_lon_45/41)*(1.22*km_lat/33)):.3f} km) vs 1.00x1.00 deg: {(1.0*km_lon_45/41)*(1.0*km_lat/33):.3f} km^2 (sqrt={math.sqrt((1.0*km_lon_45/41)*(1.0*km_lat/33)):.3f} km), ratio={1.22**2:.4f}x (+{(1.22**2-1)*100:.2f}%)")

    # 5d. Check convert_libradtran_data_to_netcdf_ipa3d_nwp.py & pre_process_data_for_CRH_uncertainty_calc.py
    for fn in [
        "offlineRT/convert_libradtran_data_to_netcdf_ipa3d_nwp.py",
        "offlineRT/pre_process_data_for_CRH_uncertainty_calc.py",
    ]:
        full = "keshtgar-etal-2024-cyclone-crh-uncertainties-main/" + fn
        if full in zf.namelist():
            txt = zf.read(full).decode("utf-8", errors="replace")
            print(f"  {fn} ({len(txt.splitlines())} lines):")
            for li, ln in enumerate(txt.splitlines(), 1):
                if any(k in ln for k in ["groupby_bins", "41", "33", "61", "49", "420", "343", "linspace"]):
                    print(f"    L{li}: {ln.strip()[:120]}")

    # 5e. Check input_for_libradtran.ipynb O2/CO2 constant density
    ip_nb = json.loads(zf.read("keshtgar-etal-2024-cyclone-crh-uncertainties-main/offlineRT/input_for_libradtran.ipynb").decode("utf-8"))
    for ci, c in enumerate(ip_nb["cells"]):
        src = "".join(c.get("source", []))
        if any(k in src for k in ["O2", "CO2", "o2", "co2", "689", "400", "20.9"]):
            for ln in src.splitlines():
                if any(k in ln for k in ["O2", "CO2", "o2", "co2", "mixing", "dens"]):
                    print(f"  input_for_libradtran.ipynb cell {ci}: {ln.strip()[:120]}")


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else ".")
