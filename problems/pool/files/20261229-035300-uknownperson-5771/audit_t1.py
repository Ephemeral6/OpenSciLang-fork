#!/usr/bin/env python3
"""Independent verification audit of Sullivan et al. (GMD 2023) / legacy-8a130eda731d.

Passively reads Copernicus XML, Zenodo code archive (AST/JSON only, never executes
author code), and Zenodo HDF5/NetCDF-4 archives via h5py. No local paths hardcoded.
"""
import argparse
import ast
import hashlib
import io
import json
import math
import os
import re
import zipfile

import h5py
import numpy as np


R_D = 287.058
R_V = 461.51
G0 = 9.80665
CPD = 1004.7
CVD = 717.6
DAYS_BY_START = {
    "20160920": 2,
    "20160922": 3,
    "20160929": 3,
    "20161002": 3,
    "20161013": 3,
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_simdict_ast(code_zip):
    src = code_zip.read("sylviasullivan-nawdex-hackathon-8cb9bee/shared/dict_nawdexsims.py").decode("utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == "simdictionary":
            for stmt in node.body:
                if isinstance(stmt, ast.Assign):
                    for t in stmt.targets:
                        if isinstance(t, ast.Name) and t.id == "simdict":
                            return ast.literal_eval(stmt.value)
    raise RuntimeError("simdict not found")


def select_analysis_indices(sim_start):
    # NAWDEX protocol drops first 24 h spinup (first 24 hourly steps; 1-indexed hourly output)
    # 20160920 runs 74 steps (days 21-22 = 48 h); 3-day runs have 98 steps (72 h)
    # Use exact last 24*ndays steps ending at index -2 (or check actual time length)
    return DAYS_BY_START[sim_start]


def spherical_area_sr(lat1, lat2, lon1, lon2):
    return (math.sin(math.radians(lat2)) - math.sin(math.radians(lat1))) * math.radians(lon2 - lon1)


def open_h5(zf, member):
    return h5py.File(io.BytesIO(zf.read(member)), "r")


def load_domain_mean_series(zf, prefix, sim, varnames):
    member = f"{prefix}{sim}.nc"
    with open_h5(zf, member) as f:
        out = {v: np.array(f[v][:], dtype=np.float64) for v in varnames}
        if "time" in f:
            out["time"] = np.array(f["time"][:], dtype=np.int64)
        if "height" in f:
            out["height"] = np.array(f["height"][:], dtype=np.float64)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    args = ap.parse_args()
    dd = args.data_dir

    cz = zipfile.ZipFile(os.path.join(dd, "code_20230419.zip"))
    simdict = parse_simdict_ast(cz)
    print(f"PARSED_SIMDICT_COUNT={len(simdict)}")

    # Read actual height profile from NB Cell 25 stdout or domain-mean fallback
    nb = json.loads(cz.read("sylviasullivan-nawdex-hackathon-8cb9bee/Figures_hackathon-article.ipynb"))
    z_km = None
    for cell in nb["cells"]:
        for out in cell.get("outputs", []):
            txt = "".join(out.get("text", []))
            if "2.9397558e+01" in txt:
                m = re.search(r"\[([^\]]+)\]", txt)
                if m:
                    z_km = np.fromstring(m.group(1), sep=" ")
                    break
        if z_km is not None:
            break
    print(f"HEIGHT_LEVELS={len(z_km)} z[29..32]={np.round(z_km[29:33], 4)}")

    # --- CE1: Fig. 4 & Eq. (1) ---
    print("\n=== CE1: FIG. 4 ALL-SKY VS CLEAR-SKY, DOUBLE-COUNTING & 14% SHARE ===")
    rz = zipfile.ZipFile(os.path.join(dd, "radheat_data.zip"))
    tz = zipfile.ZipFile(os.path.join(dd, "temp_tendencies_data.zip"))

    def day_slice(arr, start_date):
        # anadaysdictionary(): skip first 24 h spinup (0..23), keep ndays * 24 h (24..24+24*nd-1)
        nd = DAYS_BY_START[start_date]
        return arr[24:24 + 24 * nd]

    for mphys in (1, 2):
        sims = [s for s, m in simdict.items() if m["res"] == "80km" and m["mphys"] == mphys]
        sims.sort()
        assert len(sims) == 5, sims
        w_sum = 0.0
        acc_r = {k: 0.0 for k in ("lw", "lwclr", "sw", "swclr")}
        acc_t = {k: 0.0 for k in ("radlw", "radsw", "dyn2", "turb", "pconv", "mphy", "tot")}
        for s in sims:
            nd = DAYS_BY_START[simdict[s]["start"]]
            r = load_domain_mean_series(
                rz, "radiative_heating_domain_mean/atmradheating_fldmean_openocean_", s,
                ["ddt_temp_radlw_fromflux", "ddt_temp_radlwclr_fromflux",
                 "ddt_temp_radsw_fromflux", "ddt_temp_radswclr_fromflux"],
            )
            t = load_domain_mean_series(
                tz, "temp_tendencies_domain_mean/3d_ddtemp_", s,
                ["ddt_temp_radlw", "ddt_temp_radsw", "ddt_temp_dyn2",
                 "ddt_temp_turb", "ddt_temp_pconv", "ddt_temp_mphy", "ddt_temp_totnwpphy"],
            )
            for k, v in [("lw", "ddt_temp_radlw_fromflux"), ("lwclr", "ddt_temp_radlwclr_fromflux"),
                         ("sw", "ddt_temp_radsw_fromflux"), ("swclr", "ddt_temp_radswclr_fromflux")]:
                acc_r[k] = acc_r[k] + nd * day_slice(r[v], simdict[s]["start"]).mean(axis=0)
            for k, v in [("radlw", "ddt_temp_radlw"), ("radsw", "ddt_temp_radsw"),
                         ("dyn2", "ddt_temp_dyn2"), ("turb", "ddt_temp_turb"),
                         ("pconv", "ddt_temp_pconv"), ("mphy", "ddt_temp_mphy"),
                         ("tot", "ddt_temp_totnwpphy")]:
                acc_t[k] = acc_t[k] + nd * day_slice(t[v], simdict[s]["start"]).mean(axis=0)
            w_sum += nd
        for k in acc_r:
            acc_r[k] /= w_sum
        for k in acc_t:
            acc_t[k] /= w_sum
        # Convert K/s -> K/d
        K_DAY = 86400.0
        # Check UT (z in 5..15 km)
        ut = (z_km >= 5.0) & (z_km <= 15.0)
        d_lw_all = np.max(np.abs(acc_t["radlw"][ut] - acc_r["lw"][ut])) * K_DAY
        d_sw_all = np.max(np.abs(acc_t["radsw"][ut] - acc_r["sw"][ut])) * K_DAY
        d_lw_clr = np.max(np.abs(acc_t["radlw"][ut] - acc_r["lwclr"][ut])) * K_DAY
        d_sw_clr = np.max(np.abs(acc_t["radsw"][ut] - acc_r["swclr"][ut])) * K_DAY
        sum_phys = acc_t["radlw"] + acc_t["radsw"] + acc_t["turb"] + acc_t["pconv"] + acc_t["mphy"]
        d_tot = np.max(np.abs(sum_phys[ut] - acc_t["tot"][ut])) * K_DAY
        print(f"80km {mphys}M (w_sum={int(w_sum)}d): max|radlw-all|={d_lw_all:.2e}, max|radsw-all|={d_sw_all:.2e}, "
              f"max|radlw-clr|={d_lw_clr:.4f}, max|radsw-clr|={d_sw_clr:.4f}, max|sumphys-tot|={d_tot:.4f} K/d")

        lw_crh = acc_r["lw"] - acc_r["lwclr"]
        sw_crh = acc_r["sw"] - acc_r["swclr"]
        true_res = acc_t["radlw"] + acc_t["radsw"] + acc_t["dyn2"] + acc_t["turb"] + acc_t["pconv"] + acc_t["mphy"]
        dc_res = true_res + lw_crh + sw_crh
        # 8-term true budget denominator: |lw_crh|+|sw_crh|+|lw_clr|+|sw_clr|+|dyn2|+|turb|+|pconv|+|mphy|
        denom8 = (np.abs(lw_crh) + np.abs(sw_crh) + np.abs(acc_r["lwclr"]) + np.abs(acc_r["swclr"])
                  + np.abs(acc_t["dyn2"]) + np.abs(acc_t["turb"]) + np.abs(acc_t["pconv"]) + np.abs(acc_t["mphy"]))
        denom_dc = (np.abs(lw_crh) + np.abs(sw_crh) + np.abs(acc_t["radlw"]) + np.abs(acc_t["radsw"])
                    + np.abs(acc_t["dyn2"]) + np.abs(acc_t["turb"]) + np.abs(acc_t["pconv"]) + np.abs(acc_t["mphy"]))
        print(f"  Double-count check (z=9.19..11.19 km):")
        for idx in (32, 31, 30, 29, 28, 27):
            tr = true_res[idx] * K_DAY
            dr = dc_res[idx] * K_DAY
            ratio = dr / tr if abs(tr) > 1e-12 else float("nan")
            sh8 = 100.0 * abs(lw_crh[idx]) / denom8[idx]
            sh_dc = 100.0 * abs(lw_crh[idx]) / denom_dc[idx]
            sh_clr = 100.0 * abs(lw_crh[idx]) / abs(acc_r["lwclr"][idx])
            print(f"    z={z_km[idx]:.2f}km: true={tr:+.4f} dc={dr:+.4f} K/d (ratio={ratio:.2f}x) | "
                  f"|LW_CRH|/8term={sh8:.2f}% | dc_den={sh_dc:.2f}% | |LW_CRH/LW_clr|={sh_clr:.2f}%")

    # Verify Cell 19 stdout matches 80km-mis-0001 (20160922, 1M) or 14-day mean dc_res
    print("  Note: checking unweighted 5-sim 1M dc_res at z[29:33]:")
    s1m = sorted([s for s, m in simdict.items() if m["res"] == "80km" and m["mphys"] == 1])
    dc_unw = 0.0
    for s in s1m:
        r = load_domain_mean_series(rz, "radiative_heating_domain_mean/atmradheating_fldmean_openocean_", s,
                                    ["ddt_temp_radlw_fromflux", "ddt_temp_radlwclr_fromflux",
                                     "ddt_temp_radsw_fromflux", "ddt_temp_radswclr_fromflux"])
        t = load_domain_mean_series(tz, "temp_tendencies_domain_mean/3d_ddtemp_", s,
                                    ["ddt_temp_radlw", "ddt_temp_radsw", "ddt_temp_dyn2",
                                     "ddt_temp_turb", "ddt_temp_pconv", "ddt_temp_mphy"])
        lw_c = day_slice(r["ddt_temp_radlw_fromflux"] - r["ddt_temp_radlwclr_fromflux"], simdict[s]["start"]).mean(0)
        sw_c = day_slice(r["ddt_temp_radsw_fromflux"] - r["ddt_temp_radswclr_fromflux"], simdict[s]["start"]).mean(0)
        tot = sum(day_slice(t[k], simdict[s]["start"]).mean(0) for k in ("ddt_temp_radlw", "ddt_temp_radsw", "ddt_temp_dyn2", "ddt_temp_turb", "ddt_temp_pconv", "ddt_temp_mphy"))
        dc_unw = dc_unw + (tot + lw_c + sw_c) / 5.0
    # Check Cell 19 first value (2.24829470e-06) vs unweighted mean at z~15 km / slice[19:54]
    c19_first = 2.24829470e-06
    c19_last = -3.15655151e-06
    diffs = [abs(dc_unw[i] - c19_first) for i in range(len(dc_unw))]
    print(f"  Unweighted dc min|match to C19[0]|={min(diffs):.2e} at idx={int(np.argmin(diffs))}; "
          f"min|match to C19[-1]|={min(abs(dc_unw[i]-c19_last) for i in range(len(dc_unw))):.2e}")

    # --- CE2: Fig. 9 hardcoded 20160922 3-day subset ---
    print("\n=== CE2: FIG. 9 20160922 3-DAY SUBSET VS FULL 14-DAY MEAN (2M tot_qi_dia) ===")
    clcz = zipfile.ZipFile(os.path.join(dd, "clc-qc-qi_data.zip"))
    ut = (z_km >= 5.0) & (z_km <= 15.0)
    groups = [
        ("80km", lambda m: m["res"] == "80km" and m["mphys"] == 2),
        ("2.5exp", lambda m: m["res"] == "2km" and m["conv"] == 0 and m["mphys"] == 2),
        ("2.5shc", lambda m: m["res"] == "2km" and m["conv"] == 2 and m["mphys"] == 2),
    ]
    peaks_14d = {}
    peaks_22 = {}
    for label, pred in groups:
        sims = sorted([s for s, m in simdict.items() if pred(m)])
        by_start = {}
        w_acc = 0.0
        w_tot = 0.0
        clc_acc = 0.0
        clc_22 = None
        for s in sims:
            st = simdict[s]["start"]
            nd = DAYS_BY_START[st]
            d = load_domain_mean_series(clcz, "clc-qc-qi_data/3dcloud_", s, ["tot_qi_dia", "clc"])
            qi_prof = day_slice(d["tot_qi_dia"], st).mean(axis=0) * 1e6  # mg/kg
            clc_prof = day_slice(d["clc"], st).mean(axis=0) * 100.0 if np.max(d["clc"]) <= 1.5 else day_slice(d["clc"], st).mean(axis=0)
            by_start[st] = (nd, float(np.max(qi_prof[ut])))
            w_acc = w_acc + nd * qi_prof
            clc_acc = clc_acc + nd * clc_prof
            w_tot += nd
            if st == "20160922":
                clc_22 = float(np.max(clc_prof[ut]))
        p14 = float(np.max((w_acc / w_tot)[ut]))
        p22 = by_start["20160922"][1]
        c14 = float(np.max((clc_acc / w_tot)[ut]))
        peaks_14d[label] = p14
        peaks_22[label] = p22
        print(f"{label} (n={len(sims)}, w={int(w_tot)}d): 20160922={p22:.3f} vs 14d={p14:.3f} mg/kg "
              f"(bias={100*(p22/p14-1):+.1f}%) | clc_22={clc_22:.2f}% vs 14d={c14:.2f}%")
        print("  per-period:", {k: round(v[1], 3) for k, v in sorted(by_start.items())})
    print(f"2.5exp/80km ratio: 20160922={peaks_22['2.5exp']/peaks_22['80km']:.2f}x vs 14d={peaks_14d['2.5exp']/peaks_14d['80km']:.2f}x")
    print(f"2.5shc/80km ratio: 20160922={peaks_22['2.5shc']/peaks_22['80km']:.2f}x vs 14d={peaks_14d['2.5shc']/peaks_14d['80km']:.2f}x")

    # --- CE3: Fig. 11 qni [kg^-1] / 1e6 labeled [L^-1] ---
    print("\n=== CE3: FIG. 11 qni UNIT ERROR & HYDROSTATIC PEAK SHIFT (2.5km exp H-x-M-x-L) ===")
    qz = zipfile.ZipFile(os.path.join(dd, "qg_qnx_for_cloudclass.zip"))
    wz = zipfile.ZipFile(os.path.join(dd, "w_temp_qv_for_cloudclass.zip"))
    sims_2exp_2m = sorted([s for s, m in simdict.items() if m["res"] == "2km" and m["conv"] == 0 and m["mphys"] == 2])
    qni_list, temp_list, w_exp_c7, w_exp_c5 = [], [], [], []
    for s in sims_2exp_2m:
        qd = load_domain_mean_series(
            qz, "qg_qnx_for_cloudclass/", s + "_qg_qnx_cloudclasses_areamean_timemean_oceanmask_applied_hq62_mq67_lq30",
            ["qni_cclass7"],
        )
        wd = load_domain_mean_series(
            wz, "w_temp_qv_for_cloudclass/", s + "_w_temp_qv_cloudclasses_areamean_timemean_oceanmask_applied_hq62_mq67_lq30",
            ["temp_cclass7", "w_cclass7", "w_cclass5"],
        )
        qni_list.append(qd["qni_cclass7"])
        temp_list.append(wd["temp_cclass7"])
        w_exp_c7.append(wd["w_cclass7"])
        w_exp_c5.append(wd["w_cclass5"])
    qni_mean = np.mean(qni_list, axis=0)
    T_mean = np.mean(temp_list, axis=0)
    # Hydrostatic upward integration from surface z=0, p0=101325 Pa
    z_m = z_km * 1000.0
    p = np.zeros_like(z_m)
    # Integrate upward from bottom (idx 74 -> 0)
    p[-1] = 101325.0 * math.exp(-G0 * z_m[-1] / (R_D * T_mean[-1]))
    for i in range(len(z_m) - 2, -1, -1):
        dz = z_m[i] - z_m[i + 1]
        Tm = 0.5 * (T_mean[i] + T_mean[i + 1])
        p[i] = p[i + 1] * math.exp(-G0 * dz / (R_D * Tm))
    rho = p / (R_D * T_mean)
    qni_plot = qni_mean / 1e6          # mg^-1 (mislabeled L^-1)
    qni_true = qni_mean * rho / 1000.0 # L^-1
    factor = 1000.0 * rho
    for i in (18, 29, 30, 44):
        print(f"  idx={i} z={z_km[i]:.2f}km: T={T_mean[i]:.2f}K p={p[i]/100:.1f}hPa rho={rho[i]:.4f} kg/m3 "
              f"plot={qni_plot[i]:.3f} true={qni_true[i]:.1f} L^-1 factor={factor[i]:.1f}x")
    ut_idx = np.where((z_km >= 5.0) & (z_km <= 15.0))[0]
    i_pk_plot = ut_idx[np.argmax(qni_plot[ut_idx])]
    i_pk_true = ut_idx[np.argmax(qni_true[ut_idx])]
    print(f"  Peak plotted: z={z_km[i_pk_plot]:.2f}km ({qni_plot[i_pk_plot]:.3f}) | "
          f"Peak true: z={z_km[i_pk_true]:.2f}km ({qni_true[i_pk_true]:.1f} L^-1) | "
          f"shift={z_km[i_pk_true]-z_km[i_pk_plot]:+.2f} km")

    # --- CE4: Fig. 12 w*100 labeled [m s^-1] ---
    print("\n=== CE4: FIG. 12 100x VERTICAL VELOCITY UNIT ERROR ===")
    for label, pred in [
        ("80km 2M", lambda m: m["res"] == "80km" and m["mphys"] == 2),
        ("2.5exp 2M", lambda m: m["res"] == "2km" and m["conv"] == 0 and m["mphys"] == 2),
        ("2.5shc 2M", lambda m: m["res"] == "2km" and m["conv"] == 2 and m["mphys"] == 2),
    ]:
        sims = sorted([s for s, m in simdict.items() if pred(m)])
        w4, w7 = [], []
        for s in sims:
            wd = load_domain_mean_series(
                wz, "w_temp_qv_for_cloudclass/", s + "_w_temp_qv_cloudclasses_areamean_timemean_oceanmask_applied_hq62_mq67_lq30",
                ["w_cclass4", "w_cclass7"],
            )
            w4.append(wd["w_cclass4"])
            w7.append(wd["w_cclass7"])
        w4m = np.mean(w4, axis=0)
        w7m = np.mean(w7, axis=0)
        print(f"  {label}: max w_cclass4(HxM)={np.max(w4m[17:45]):.5f} m/s ({100*np.max(w4m[17:45]):.2f} cm/s) | "
              f"max w_cclass7(HxMxL)={np.max(w7m[17:45]):.5f} m/s ({100*np.max(w7m[17:45]):.2f} cm/s)")
    print(f"  10 km lift time at 3.5 m/s={10000/3.5/60:.1f} min vs at 0.03595 m/s={10000/0.03595/3600:.1f} hr")

    # --- CE5: Fig. 13 omega500_pdf.nc ---
    print("\n=== CE5: FIG. 13 OMEGA500_PDF.NC ===")
    ccfz = zipfile.ZipFile(os.path.join(dd, "ccf_data.zip"))
    pdf_names = sorted([n for n in ccfz.namelist() if n.endswith("_omega500_pdf.nc")])
    print(f"  Total *_omega500_pdf.nc files in ccf_data.zip: {len(pdf_names)}")
    for sim_label, sim_id in [("80km-2M-20160922", "nawdexnwp-80km-mis-0002"),
                              ("2km-exp-2M-20160922", "nawdexnwp-2km-mis-0002")]:
        m = f"ccf_data/{sim_id}_omega500_pdf.nc"
        if m in pdf_names:
            with open_h5(ccfz, m) as f:
                bins = np.array(f["bins"][:], dtype=np.float64)
                pdf = np.array(f["omega_pdf"][:], dtype=np.float64)
                db = float(bins[1] - bins[0])
                print(f"  {sim_label}: bins[0..1]={bins[:2].tolist()} bins[-1]={bins[-1]:.2f} d_omega={db:.4f} "
                      f"sum(pdf)={pdf.sum():.4f} sum*d_omega={pdf.sum()*db:.4f} peak_pdf={pdf.max():.4f} "
                      f"peak_bin_pct={100*db*pdf.max():.2f}%")
    rho500 = 50000.0 / (R_D * 255.0)
    print(f"  Hydrostatic at 500hPa, 255K: rho={rho500:.4f} kg/m3, rho*g={rho500*G0:.2f} Pa/m => "
          f"+1.0 Pa/s = {-1.0/(rho500*G0):.4f} m/s")

    # --- CE6: Domain cropping, cpd/cvd, IPSL/MPI ---
    print("\n=== CE6: DOMAIN CROPPING & CONSTANT RATIO ===")
    a_full = spherical_area_sr(23, 80, -78, 40)
    a_icon = spherical_area_sr(31, 72, -64, 25)
    a_amip = spherical_area_sr(32, 71, -63, 24)
    print(f"  Areas (sr): stated={a_full:.4f}, ICON(31-72N,64W-25E)={a_icon:.4f} ({100*a_icon/a_full:.2f}%), "
          f"AMIP/CS(32-71N,63W-24E)={a_amip:.4f} ({100*a_amip/a_full:.2f}%)")
    print(f"  c_pd/c_vd = {CPD/CVD:.4f}")
    print(f"  IPSL/MPI from NB C13 stdout: full={-2.17429217746022/-0.36162071352845204:.3f}x, "
          f"UT={-1.1319149032124185/-0.3566271495106222:.3f}x")

    # --- CE7: Day-weighting bias ---
    print("\n=== CE7: UNWEIGHTED 5-SIM VS 14-DAY WEIGHT ===")
    print(f"  2-day 20160920: unweighted=20.00% vs day-weighted={100*2/14:.2f}% (overweight={100*(0.2/(2/14)-1):+.1f}%)")

    # --- CE8: Microphysics Eqs. (4), (5), (10), (12) ---
    print("\n=== CE8: MICROPHYSICS EQS. (4), (5), (10), (12) ===")
    print(f"  Eq.(4) tau(1e3 s^-1)={1/1e3*1e3:.1f} ms vs tau(1e-3 s^-1)={1/1e-3:.1f} s (ratio={1e3/1e-3:.0e}x)")
    for T_eval, T_cut, exp_p, name in [(223.76, 237.0, 1.2044, "imm@10.39km"), (217.49, 220.0, 1.4705, "dep@13.19km")]:
        val = (complex(T_eval - T_cut)) ** exp_p
        print(f"  Eq.(10) {name}: ({T_eval}-{T_cut})^{exp_p} = {val.real:.2f}{val.imag:+.2f}j")
    # Slope comparison: dep |d ln C_INP / dT| = 0.0406 * 1.4705 * (T-220)^0.4705 vs 0.200 K^-1
    T_cross = 220.0 + (0.200 / (0.0406 * 1.4705)) ** (1.0 / 0.4705)
    slope_225 = 0.0406 * 1.4705 * (225.0 - 220.0) ** 0.4705
    print(f"  Eq.(10) dep slope @225K={slope_225:.4f} K^-1 (<0.200); crossover T={T_cross:.2f} K")
    # Eq.(12) k_ice vs k_air inflation factor at 250 K and 270 K
    L_iv = 2.834e6
    D_v = 2.2e-5
    k_air = 0.024
    k_ice = 2.20
    for T_k, p_si in [(250.0, 76.0), (270.0, 470.0)]:
        r_diff = R_V * T_k / (p_si * D_v)
        r_th_air = (L_iv / (k_air * T_k)) * (L_iv / (R_V * T_k) - 1.0)
        r_th_ice = (L_iv / (k_ice * T_k)) * (L_iv / (R_V * T_k) - 1.0)
        infl = (r_diff + r_th_air) / (r_diff + r_th_ice)
        print(f"  Eq.(12) T={T_k:.0f}K p_si={p_si:.0f}Pa: R_th(air)/R_th(ice)={r_th_air/r_th_ice:.1f}x, "
              f"growth inflation={infl:.3f}x")


if __name__ == "__main__":
    main()
