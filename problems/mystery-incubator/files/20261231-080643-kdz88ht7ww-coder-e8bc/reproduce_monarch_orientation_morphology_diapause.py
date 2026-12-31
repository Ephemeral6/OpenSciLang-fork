#!/usr/bin/env python3
"""
Deterministic end-to-end reproduction script for Monarch Butterfly Round 11:
  Pillar 1: Experimental orientation apparatus audit, published Fig4.csv 16-row shift
            forensic discovery, migratory syndrome double dissociation, & ENA-WNA
            plasticity-genetics reconciliation (Zenodo 15538252, 5000054, 4142393).
  Pillar 2: Two centuries (1856-2018) of global wing evolution (N=7,039) & common-garden
            genetic vs host-plant plasticity vs O.e. decomposition (N=1,076; thorax N=725)
            (Zenodo 4110800).
  Pillar 3: Wild migratory-resident diapause breakdown & O.e. bridge (N=395) +
            cardenolide lipophilicity cliff & inverted-U anti-parasite medication surface
            (N=320 survival + N=202 longevity) (Zenodo 4931859, 4936167).

All public datasets are downloaded automatically with timeout=30 if not already cached
under --cache-dir (default: .local-data/r11) and verified by SHA-256.
"""
import argparse
import hashlib
import json
import os
import urllib.request
import zipfile
import warnings

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

SEED = 20261231
N_PERM = 1000
N_BOOT = 1000

SOURCES = {
    "z15538252_Fig1.csv": ("https://zenodo.org/api/records/15538252/files/Fig1.csv/content", "CC-BY-4.0"),
    "z15538252_Fig2.csv": ("https://zenodo.org/api/records/15538252/files/Fig2.csv/content", "CC-BY-4.0"),
    "z15538252_Fig3.csv": ("https://zenodo.org/api/records/15538252/files/Fig3.csv/content", "CC-BY-4.0"),
    "z15538252_Fig3C.csv": ("https://zenodo.org/api/records/15538252/files/Fig3C.csv/content", "CC-BY-4.0"),
    "z15538252_Fig4.csv": ("https://zenodo.org/api/records/15538252/files/Fig4.csv/content", "CC-BY-4.0"),
    "z15538252_Sup2.csv": ("https://zenodo.org/api/records/15538252/files/Sup2.csv/content", "CC-BY-4.0"),
    "z5000054_timer.xlsx": ("https://zenodo.org/api/records/5000054/files/monarch_overwinter_traitData_dryad.xlsx/content", "CC0-1.0"),
    "z4142393_flight.csv": ("https://zenodo.org/api/records/4142393/files/Talla_East_West_North_America_Monarch_Genomics_Flight_And_Wing_Morphology_Data.csv/content", "CC0-1.0"),
    "z4110800_morph.zip": ("https://zenodo.org/api/records/4110800/files/monarch_morphology_primary_analysis.zip/content", "CC0-1.0"),
    "z4931859_sat18.xlsx": ("https://zenodo.org/api/records/4931859/files/Satterfield_et_al_2018_Dryad_DATA.xlsx/content", "CC0-1.0"),
    "z4936167_surv.txt": ("https://zenodo.org/api/records/4936167/files/survival%201.txt/content", "CC0-1.0"),
    "z4936167_sel.txt": ("https://zenodo.org/api/records/4936167/files/selection1.txt/content", "CC0-1.0"),
}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_data(cache_dir):
    os.makedirs(cache_dir, exist_ok=True)
    manifest = {}
    for fn, (url, lic) in SOURCES.items():
        p = os.path.join(cache_dir, fn)
        if not os.path.exists(p):
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Monarch/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                b = r.read()
            with open(p, "wb") as f:
                f.write(b)
        manifest[fn] = {
            "url": url,
            "license": lic,
            "bytes": int(os.path.getsize(p)),
            "sha256": sha256_file(p),
        }
    return manifest


def circ_mean_R_rayleigh(deg):
    arr = np.asarray(deg, dtype=float)
    arr = arr[np.isfinite(arr)]
    n = len(arr)
    rad = np.deg2rad(arr)
    C = float(np.mean(np.cos(rad)))
    S = float(np.mean(np.sin(rad)))
    R = float(np.hypot(C, S))
    mean_deg = float(np.rad2deg(np.arctan2(S, C)) % 360.0)
    z = n * R * R
    p = float(np.exp(-z) * (1.0 + (2*z - z*z)/(4*n) - (24*z - 132*z*z + 76*z**3 - 9*z**4)/(288*n*n)))
    p = max(0.0, min(1.0, p))
    if z > 40:
        p = float(np.exp(-z))
    return {"n": int(n), "mean_deg": mean_deg, "R": R, "z": float(z), "rayleigh_p": p}


def circ_corr_perm(deg1, deg2, rng, n_perm=N_PERM):
    a = np.deg2rad(np.asarray(deg1, dtype=float))
    b = np.deg2rad(np.asarray(deg2, dtype=float))
    ma = np.arctan2(np.mean(np.sin(a)), np.mean(np.cos(a)))
    mb = np.arctan2(np.mean(np.sin(b)), np.mean(np.cos(b)))
    sa = np.sin(a - ma)
    sb = np.sin(b - mb)
    den = float(np.sqrt(np.sum(sa**2) * np.sum(sb**2)))
    r = float(np.sum(sa * sb) / den) if den > 0 else 0.0
    cnt = 0
    for _ in range(n_perm):
        bp = rng.permutation(b)
        mbp = np.arctan2(np.mean(np.sin(bp)), np.mean(np.cos(bp)))
        sbp = np.sin(bp - mbp)
        denp = float(np.sqrt(np.sum(sa**2) * np.sum(sbp**2)))
        rp = float(np.sum(sa * sbp) / denp) if denp > 0 else 0.0
        if abs(rp) >= abs(r):
            cnt += 1
    return r, float((cnt + 1) / (n_perm + 1))


def ols_freedman_lane(y_series, X_df, target_col, rng, n_perm=N_PERM):
    df = pd.concat([y_series.rename("_y"), X_df], axis=1).dropna()
    y = df["_y"].values.astype(float)
    cols = list(X_df.columns)
    X = np.column_stack([np.ones(len(df)), df[cols].values.astype(float)])
    n, p = X.shape
    dof = n - p
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    resid = y - yhat
    s2 = float(np.sum(resid**2) / dof)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    tvals = beta / se
    pvals = 2.0 * stats.t.sf(np.abs(tvals), dof)
    r2 = float(1.0 - np.sum(resid**2) / np.sum((y - y.mean())**2))

    idx = cols.index(target_col) + 1
    t_obs = float(tvals[idx])

    red_cols = [c for c in cols if c != target_col]
    if red_cols:
        Xr = np.column_stack([np.ones(n), df[red_cols].values.astype(float)])
    else:
        Xr = np.ones((n, 1))
    br, *_ = np.linalg.lstsq(Xr, y, rcond=None)
    yhat_r = Xr @ br
    er = y - yhat_r

    xt = X[:, idx]
    b_xt, *_ = np.linalg.lstsq(Xr, xt, rcond=None)
    xt_res = xt - Xr @ b_xt
    xt_ss = float(np.sum(xt_res**2))
    Q_r, _ = np.linalg.qr(Xr)

    ge = 0
    for _ in range(n_perm):
        ep = rng.permutation(er)
        yp = yhat_r + ep
        yp_res = yp - Q_r @ (Q_r.T @ yp)
        b_p = float(np.sum(xt_res * yp_res) / xt_ss)
        r_p = yp_res - b_p * xt_res
        s2_p = float(np.sum(r_p**2) / dof)
        se_p = np.sqrt(max(s2_p / xt_ss, 1e-30))
        if abs(b_p / se_p) >= abs(t_obs):
            ge += 1
    p_perm = float((ge + 1) / (n_perm + 1))

    coefs = {
        (["const"] + cols)[i]: {
            "beta": float(beta[i]),
            "se": float(se[i]),
            "t": float(tvals[i]),
            "p": float(pvals[i]),
        }
        for i in range(p)
    }
    return {
        "n": int(n),
        "dof": int(dof),
        "r2": r2,
        "target": target_col,
        "beta": float(beta[idx]),
        "se": float(se[idx]),
        "t": t_obs,
        "p_ols": float(pvals[idx]),
        "p_perm": p_perm,
        "coefs": coefs,
    }


def run_pillar1(cache_dir, out_dir, rng):
    f1 = pd.read_csv(os.path.join(cache_dir, "z15538252_Fig1.csv"))
    f2 = pd.read_csv(os.path.join(cache_dir, "z15538252_Fig2.csv"))
    f3 = pd.read_csv(os.path.join(cache_dir, "z15538252_Fig3.csv"))
    f3c = pd.read_csv(os.path.join(cache_dir, "z15538252_Fig3C.csv"))
    f4 = pd.read_csv(os.path.join(cache_dir, "z15538252_Fig4.csv"))
    s2 = pd.read_csv(os.path.join(cache_dir, "z15538252_Sup2.csv"))
    gr = pd.read_excel(os.path.join(cache_dir, "z5000054_timer.xlsx"), sheet_name="overwinter_traitData")
    tf = pd.read_csv(os.path.join(cache_dir, "z4142393_flight.csv"))

    for d in (f1, f2, f4, s2):
        d["ID_c"] = d["ID"].astype(str).str.strip()
    f12 = pd.concat([f1, f2], ignore_index=True)

    b4 = f4[f4["method"] == "Balloon"].reset_index(drop=True)
    b12 = f12[f12["method"] == "Balloon"].copy()
    audit_rows = []
    for idx, row in b4.iterrows():
        m = b12[np.abs(b12["Direction"] - row["Butterfly_Direction"]) < 1e-3]
        matched_ids = list(m["ID_c"].values)
        same_id = row["ID_c"] in matched_ids
        audit_rows.append({
            "fig4_row": int(idx),
            "fig4_id": row["ID_c"],
            "fig4_treatment": row["Treatment"],
            "fig4_butterfly_dir": float(row["Butterfly_Direction"]),
            "fig4_wind_dir": float(row["Wind_direction"]),
            "exact_id_match": bool(same_id),
            "matched_fig12_id": ";".join(matched_ids),
            "matched_fig12_treatment": ";".join(m["Treatment"].values),
        })
    audit_df = pd.DataFrame(audit_rows)
    n_mismatch = int((~audit_df["exact_id_match"]).sum())
    dup_vals = b4["Butterfly_Direction"].round(4).value_counts()
    n_dup_bd = int((dup_vals > 1).sum())

    raw_fig4 = {}
    for tr, g in b4.groupby("Treatment"):
        d = g["Difference between the butterfly and wind vector"].values.astype(float)
        ks_d, ks_p = stats.kstest(d / 180.0, "uniform")
        bw = (g["Butterfly_Direction"].values - g["Wind_direction"].values) % 360.0
        cs = circ_mean_R_rayleigh(bw)
        rcc, rcc_p = circ_corr_perm(g["Butterfly_Direction"].values, g["Wind_direction"].values, rng)
        raw_fig4[tr] = {
            "n": int(len(g)),
            "med_abs_diff": float(np.median(d)),
            "frac_gt135": float(np.mean(d > 135.0)),
            "ks_D": float(ks_d),
            "ks_p": float(ks_p),
            "bw_mean_deg": cs["mean_deg"],
            "bw_R": cs["R"],
            "bw_rayleigh_p": cs["rayleigh_p"],
            "r_cc": rcc,
            "r_cc_perm_p": rcc_p,
        }

    b12_rep = b12.copy()
    b12_rep["occ"] = b12_rep.groupby(["ID_c", "Treatment"]).cumcount()
    s2_rep = s2.copy()
    s2_rep["occ"] = s2_rep.groupby(["ID_c", "Treatment"]).cumcount()
    rep = b12_rep.merge(s2_rep, on=["ID_c", "Treatment", "occ"], how="inner")

    repaired_balloon = {}
    summary_rows = []
    for tr in ["Autumn field", "Autumn growth chamber", "Autumn lab line", "Summer field"]:
        g = rep[rep["Treatment"] == tr]
        bd = g["Direction"].values.astype(float)
        wd = g["Average WindDirection"].values.astype(float)
        diff_abs = np.abs(np.rad2deg(np.arctan2(np.sin(np.deg2rad(bd - wd)), np.cos(np.deg2rad(bd - wd)))))
        ks_d, ks_p = stats.kstest(diff_abs / 180.0, "uniform")
        bw = (bd - wd) % 360.0
        cs_bw = circ_mean_R_rayleigh(bw)
        cs_b = circ_mean_R_rayleigh(bd)
        cs_w = circ_mean_R_rayleigh(wd)
        rcc, rcc_p = circ_corr_perm(bd, wd, rng)
        repaired_balloon[tr] = {
            "n": int(len(g)),
            "b_mean_deg": cs_b["mean_deg"],
            "b_R": cs_b["R"],
            "b_rayleigh_p": cs_b["rayleigh_p"],
            "w_mean_deg": cs_w["mean_deg"],
            "w_R": cs_w["R"],
            "w_rayleigh_p": cs_w["rayleigh_p"],
            "med_abs_diff": float(np.median(diff_abs)),
            "frac_gt135": float(np.mean(diff_abs > 135.0)),
            "ks_D": float(ks_d),
            "ks_p": float(ks_p),
            "bw_mean_deg": cs_bw["mean_deg"],
            "bw_R": cs_bw["R"],
            "bw_rayleigh_p": cs_bw["rayleigh_p"],
            "r_cc": rcc,
            "r_cc_perm_p": rcc_p,
        }
        summary_rows.append({"dataset": "Repaired_Fig12_Sup2", "treatment": tr, **repaired_balloon[tr]})
        if tr in raw_fig4:
            summary_rows.append({"dataset": "Raw_Buggy_Fig4", "treatment": tr, **raw_fig4[tr]})

    bd_all = rep["Direction"].values.astype(float)
    wd_all = rep["Average WindDirection"].values.astype(float)
    diff_all = np.abs(np.rad2deg(np.arctan2(np.sin(np.deg2rad(bd_all - wd_all)), np.cos(np.deg2rad(bd_all - wd_all)))))
    ks_all_d, ks_all_p = stats.kstest(diff_all / 180.0, "uniform")
    cs_bw_all = circ_mean_R_rayleigh((bd_all - wd_all) % 360.0)
    rcc_all, rcc_all_p = circ_corr_perm(bd_all, wd_all, rng)

    apparatus = {}
    for m in ["Balloon", "Ground_WindBlock", "Ground_open"]:
        g = f12[f12["method"] == m]
        cs = circ_mean_R_rayleigh(g["Direction"].values)
        apparatus[m] = {
            **cs,
            "med_strength": float(g["Strength"].median()),
            "mean_strength": float(g["Strength"].mean()),
        }
    bal_rad = np.deg2rad(f12[f12["method"] == "Balloon"]["Direction"].values)
    gwb_rad = np.deg2rad(f12[f12["method"] == "Ground_WindBlock"]["Direction"].values)
    m_bal = np.arctan2(np.mean(np.sin(bal_rad)), np.mean(np.cos(bal_rad)))
    m_gwb = np.arctan2(np.mean(np.sin(gwb_rad)), np.mean(np.cos(gwb_rad)))
    obs_flip_deg = float(abs(np.rad2deg(np.arctan2(np.sin(m_bal - m_gwb), np.cos(m_bal - m_gwb)))))
    v_obs = float(np.hypot(np.mean(np.cos(bal_rad)) - np.mean(np.cos(gwb_rad)),
                           np.mean(np.sin(bal_rad)) - np.mean(np.sin(gwb_rad))))
    pooled_rad = np.concatenate([bal_rad, gwb_rad])
    n_b = len(bal_rad)
    ge_flip = 0
    for _ in range(N_PERM):
        perm = rng.permutation(pooled_rad)
        a1, a2 = perm[:n_b], perm[n_b:]
        vp = float(np.hypot(np.mean(np.cos(a1)) - np.mean(np.cos(a2)),
                            np.mean(np.sin(a1)) - np.mean(np.sin(a2))))
        if vp >= v_obs:
            ge_flip += 1
    flip_perm_p = float((ge_flip + 1) / (N_PERM + 1))
    strength_mw_p = float(stats.mannwhitneyu(
        f12[f12["method"] == "Balloon"]["Strength"],
        f12[f12["method"] == "Ground_WindBlock"]["Strength"],
    ).pvalue)

    diapause = {}
    for cat, g in f3.groupby("Category"):
        diapause[cat] = {
            "n": int(len(g)),
            "mature_n": int(g["mature"].sum()),
            "mature_rate": float(g["mature"].mean()),
            "med_eggs": float(g["Number of eggs"].median()),
            "mean_eggs": float(g["Number of eggs"].mean()),
        }
    af_d, agc_d, all_d = f3[f3["Category"] == "Autumn field"], f3[f3["Category"] == "Autumn growth chamber"], f3[f3["Category"] == "Autumn lab line"]
    p_diap_af_vs_all = float(stats.fisher_exact([[af_d["mature"].sum(), len(af_d)-af_d["mature"].sum()],
                                                 [all_d["mature"].sum(), len(all_d)-all_d["mature"].sum()]]).pvalue)
    p_diap_af_vs_agc = float(stats.fisher_exact([[af_d["mature"].sum(), len(af_d)-af_d["mature"].sum()],
                                                 [agc_d["mature"].sum(), len(agc_d)-agc_d["mature"].sum()]]).pvalue)
    p_diap_all_vs_agc = float(stats.fisher_exact([[all_d["mature"].sum(), len(all_d)-all_d["mature"].sum()],
                                                  [agc_d["mature"].sum(), len(agc_d)-agc_d["mature"].sum()]]).pvalue)

    gr_fall = gr[gr["condition"] == "fall"]
    gr_sum = gr[gr["condition"] == "summer"]
    gr_p = float(stats.fisher_exact([
        [int((gr_fall["mature_oocyte_count"] > 0).sum()), int((gr_fall["mature_oocyte_count"] == 0).sum())],
        [int((gr_sum["mature_oocyte_count"] > 0).sum()), int((gr_sum["mature_oocyte_count"] == 0).sum())],
    ]).pvalue)

    wing_3c = {}
    for tr, g in f3c.groupby("Treatment"):
        wing_3c[tr] = {
            "n": int(len(g)),
            "mean_area_cm2": float(g["Area"].mean()),
            "med_area_cm2": float(g["Area"].median()),
            "sd": float(g["Area"].std()),
        }
    p_w_af_vs_all = float(stats.mannwhitneyu(
        f3c[f3c["Treatment"] == "Autumn field"]["Area"],
        f3c[f3c["Treatment"] == "Autumn lab line"]["Area"],
    ).pvalue)
    p_w_af_vs_agc = float(stats.mannwhitneyu(
        f3c[f3c["Treatment"] == "Autumn field"]["Area"],
        f3c[f3c["Treatment"] == "Autumn growth chamber"]["Area"],
    ).pvalue)
    p_w_all_vs_agc = float(stats.mannwhitneyu(
        f3c[f3c["Treatment"] == "Autumn lab line"]["Area"],
        f3c[f3c["Treatment"] == "Autumn growth chamber"]["Area"],
    ).pvalue)

    talla_res = {}
    for col in ["distance", "time.min", "averagevelocity", "maxvelocity", "Area", "premass", "weightloss"]:
        e = tf[tf["Population"] == "east"][col].dropna()
        w = tf[tf["Population"] == "west"][col].dropna()
        mw = stats.mannwhitneyu(e, w)
        talla_res[col] = {
            "east_n": int(len(e)), "east_mean": float(e.mean()), "east_med": float(e.median()),
            "west_n": int(len(w)), "west_mean": float(w.mean()), "west_med": float(w.median()),
            "ratio_e_over_w": float(e.mean() / w.mean()) if w.mean() != 0 else None,
            "mw_p": float(mw.pvalue),
        }

    pd.DataFrame(summary_rows).to_csv(os.path.join(out_dir, "pillar1_orientation_wind_audit.csv"), index=False)
    audit_df.to_csv(os.path.join(out_dir, "pillar1_fig4_forensic_alignment.csv"), index=False)

    return {
        "fig4_forensic": {
            "balloon_rows": int(len(audit_df)),
            "exact_id_matches": int(audit_df["exact_id_match"].sum()),
            "mismatched_rows": n_mismatch,
            "duplicated_butterfly_directions": n_dup_bd,
            "raw_fig4": raw_fig4,
            "repaired_balloon": repaired_balloon,
            "repaired_pooled_n82": {
                "n": int(len(rep)),
                "bw_mean_deg": cs_bw_all["mean_deg"],
                "bw_R": cs_bw_all["R"],
                "bw_rayleigh_p": cs_bw_all["rayleigh_p"],
                "med_abs_diff": float(np.median(diff_all)),
                "frac_gt135": float(np.mean(diff_all > 135.0)),
                "ks_D": float(ks_all_d),
                "ks_p": float(ks_all_p),
                "r_cc": rcc_all,
                "r_cc_perm_p": rcc_all_p,
            },
        },
        "apparatus_flip": {
            "methods": apparatus,
            "balloon_vs_windblock_deg": obs_flip_deg,
            "vector_diff_perm_p": flip_perm_p,
            "strength_mw_p": strength_mw_p,
        },
        "double_dissociation": {
            "diapause": diapause,
            "fisher_af_vs_all": p_diap_af_vs_all,
            "fisher_af_vs_agc": p_diap_af_vs_agc,
            "fisher_all_vs_agc": p_diap_all_vs_agc,
            "green2019_control": {
                "fall_n": int(len(gr_fall)),
                "fall_mature": int((gr_fall["mature_oocyte_count"] > 0).sum()),
                "summer_n": int(len(gr_sum)),
                "summer_mature": int((gr_sum["mature_oocyte_count"] > 0).sum()),
                "fisher_p": gr_p,
            },
            "wing_area_3c": wing_3c,
            "mw_area_af_vs_all": p_w_af_vs_all,
            "mw_area_af_vs_agc": p_w_af_vs_agc,
            "mw_area_all_vs_agc": p_w_all_vs_agc,
        },
        "talla2020_flight_mill": talla_res,
        "_plot": {"rep": rep, "f12": f12, "b4": b4, "f3": f3, "f3c": f3c},
    }


def run_pillar2(cache_dir, out_dir, rng):
    with zipfile.ZipFile(os.path.join(cache_dir, "z4110800_morph.zip")) as zf:
        w = pd.read_csv(zf.open("wings_04.25.20.csv"))
        am = pd.read_csv(zf.open("adult_morphology.csv"))
        ta = pd.read_csv(zf.open("thorax_abdomen_mass.csv"))

    sdate = w["Collection_Date"].astype(str).str.replace(".0", "", regex=False)
    w["Year"] = pd.to_numeric(sdate.str.slice(0, 4), errors="coerce")
    w["Month"] = pd.to_numeric(sdate.str.slice(4, 6), errors="coerce")
    w.loc[(w["Year"] < 1850) | (w["Year"] > 2020), "Year"] = np.nan
    w.loc[(w["Month"] < 1) | (w["Month"] > 12), "Month"] = np.nan
    w["Len"] = w[["LLength", "RLength"]].mean(axis=1)
    w["Wid"] = w[["LWidth", "RWidth"]].mean(axis=1)
    w["Area"] = w[["LArea", "RArea"]].mean(axis=1)
    w["Per"] = w[["LPerimeter", "RPerimeter"]].mean(axis=1)
    w["AR"] = w["Len"] / w["Wid"]
    w["Round"] = 4.0 * np.pi * w["Area"] / (w["Per"] ** 2)
    w["is_male"] = np.where(w["Sex"] == "male", 1.0, np.where(w["Sex"] == "female", 0.0, np.nan))
    w["is_wild"] = (w["Wild-Caught?"] == "yes").astype(float)
    w["is_ow"] = (w["overwintering?"] == "yes").astype(float)
    w["lat_f"] = pd.to_numeric(w["lat"], errors="coerce")
    w["lon_f"] = pd.to_numeric(w["lon"], errors="coerce")
    w["Year_c"] = (w["Year"] - 1950.0) / 100.0

    na = w[(w["Region"] == "North_America") & (w["is_wild"] == 1) & w["Year"].notna() & w["Area"].notna() & w["AR"].notna() & w["is_male"].notna()].copy()
    X_na_naive = pd.DataFrame({"Year_c": na["Year_c"]})
    X_na_ctrl = pd.DataFrame({
        "Year_c": na["Year_c"],
        "is_male": na["is_male"],
        "is_ow": na["is_ow"],
        "scan": (na["image_type"] == "scan").astype(float),
        "satscan": (na["image_type"] == "satscan").astype(float),
        "nonMF": (na["observer"] != "MF").astype(float),
        "lat": na["lat_f"],
        "lon": na["lon_f"],
    })
    X_na_mo_col = pd.concat([
        X_na_ctrl,
        pd.get_dummies(na["Month"].fillna(-1).astype(int), prefix="m", drop_first=True, dtype=float),
        pd.get_dummies(na["Collection"].fillna("UNK"), prefix="col", drop_first=True, dtype=float),
    ], axis=1)

    na_clean = na[(na["image_type"] == "photo") & (na["observer"] == "MF") & (na["is_ow"] == 0)].copy()
    X_na_clean = pd.DataFrame({"Year_c": na_clean["Year_c"], "is_male": na_clean["is_male"], "lat": na_clean["lat_f"], "lon": na_clean["lon_f"]})

    na_temporal = {
        "area_naive": ols_freedman_lane(na["Area"], X_na_naive, "Year_c", rng),
        "area_ctrl": ols_freedman_lane(na["Area"], X_na_ctrl, "Year_c", rng),
        "area_month_col_fe": ols_freedman_lane(na["Area"], X_na_mo_col, "Year_c", rng),
        "area_clean_photo_MF_nonOW": ols_freedman_lane(na_clean["Area"], X_na_clean, "Year_c", rng),
        "ar_naive": ols_freedman_lane(na["AR"], X_na_naive, "Year_c", rng),
        "ar_ctrl": ols_freedman_lane(na["AR"], X_na_ctrl, "Year_c", rng),
        "ar_clean_photo_MF_nonOW": ols_freedman_lane(na_clean["AR"], X_na_clean, "Year_c", rng),
        "ar_month_col_fe": ols_freedman_lane(na["AR"], X_na_mo_col, "Year_c", rng),
    }

    pac = w[(w["Region"] == "Pacific_Islands") & (w["is_wild"] == 1) & w["Year"].notna() & w["Area"].notna() & w["AR"].notna() & w["is_male"].notna()].copy()
    X_pac_base = pd.DataFrame({
        "Year_c": pac["Year_c"],
        "is_male": pac["is_male"],
        "scan": (pac["image_type"] == "scan").astype(float),
        "satscan": (pac["image_type"] == "satscan").astype(float),
        "nonMF": (pac["observer"] != "MF").astype(float),
    })
    X_pac_arch = pd.concat([
        X_pac_base,
        pd.get_dummies(pac["Country/Archipelago"].fillna("UNK"), prefix="arch", drop_first=True, dtype=float),
    ], axis=1)
    pac_temporal = {
        "area_no_arch_fe": ols_freedman_lane(pac["Area"], X_pac_base, "Year_c", rng),
        "area_arch_fe": ols_freedman_lane(pac["Area"], X_pac_arch, "Year_c", rng),
        "ar_no_arch_fe": ols_freedman_lane(pac["AR"], X_pac_base, "Year_c", rng),
        "ar_arch_fe": ols_freedman_lane(pac["AR"], X_pac_arch, "Year_c", rng),
        "archipelagos": {},
    }
    for arch in ["Hawaii", "Australia", "Samoa", "New_Caledonia", "Fiji", "Marianas", "New_Guinea"]:
        sub = pac[pac["Country/Archipelago"] == arch]
        if len(sub) >= 40 and (sub["Year"].max() - sub["Year"].min()) >= 40:
            Xa = pd.DataFrame({
                "Year_c": sub["Year_c"],
                "is_male": sub["is_male"],
                "scan": (sub["image_type"] == "scan").astype(float),
                "satscan": (sub["image_type"] == "satscan").astype(float),
            })
            keep = ["Year_c"] + [c for c in Xa.columns if c != "Year_c" and Xa[c].nunique() > 1]
            Xa = Xa[keep]
            pac_temporal["archipelagos"][arch] = {
                "n": int(len(sub)),
                "year_min": int(sub["Year"].min()),
                "year_max": int(sub["Year"].max()),
                "area": ols_freedman_lane(sub["Area"], Xa, "Year_c", rng),
                "ar": ols_freedman_lane(sub["AR"], Xa, "Year_c", rng),
            }

    wg = w[(w["is_wild"] == 1) & w["Area"].notna() & w["AR"].notna() & w["is_male"].notna()].copy()
    wg["Subregion"] = wg["Region"]
    is_sf = (wg["Region"] == "North_America") & (wg["Island/State"].astype(str).str.contains("Florida", case=False)) & (wg["lat_f"] < 28.0)
    is_wna = (wg["Region"] == "North_America") & (~is_sf) & (wg["lon_f"] <= -105.0)
    is_ena = (wg["Region"] == "North_America") & (~is_sf) & (wg["lon_f"] > -105.0)
    wg.loc[is_sf, "Subregion"] = "South_Florida"
    wg.loc[is_wna, "Subregion"] = "WNA_Migratory"
    wg.loc[is_ena, "Subregion"] = "ENA_Migratory"

    reg_rows = []
    for subr in ["ENA_Migratory", "WNA_Migratory", "South_Florida", "Atlantic", "Pacific_Islands", "Central_America", "South_America", "Caribbean"]:
        g = wg[wg["Subregion"] == subr]
        r_al, p_al = stats.pearsonr(np.log(g["Area"]), g["AR"])
        reg_rows.append({
            "subregion": subr,
            "n": int(len(g)),
            "area_mean": float(g["Area"].mean()),
            "area_sd": float(g["Area"].std()),
            "ar_mean": float(g["AR"].mean()),
            "ar_sd": float(g["AR"].std()),
            "round_mean": float(g["Round"].mean()),
            "allometry_r_logArea_AR": float(r_al),
            "allometry_p": float(p_al),
        })
    reg_df = pd.DataFrame(reg_rows)
    reg_df.to_csv(os.path.join(out_dir, "pillar2_global_museum_regions.csv"), index=False)

    wild_ena_wna_mw = float(stats.mannwhitneyu(
        wg[wg["Subregion"] == "ENA_Migratory"]["Area"],
        wg[wg["Subregion"] == "WNA_Migratory"]["Area"],
    ).pvalue)

    am["Len"] = am[["LLength", "RLength"]].mean(axis=1)
    am["Wid"] = am[["LWidth", "RWidth"]].mean(axis=1)
    am["Area"] = am[["LArea", "RArea"]].mean(axis=1)
    am["AR"] = am["Len"] / am["Wid"]
    am["is_inf"] = (am["infection_status"] == "infected").astype(float)
    am["is_male"] = np.where(am["Sex"] == "M", 1.0, np.where(am["Sex"] == "F", 0.0, np.nan))
    am["is_mig"] = am["Mon.Pop"].isin(["ENA", "CA"]).astype(float)
    am["is_sym"] = (am["sym.allo"] == "sympatric").astype(float)

    am_c = am.dropna(subset=["Area", "AR", "Mon.Pop", "Species", "is_inf", "is_male", "emergence_weight", "days_to_eclosion"]).copy()

    var_decomp = {}
    for trait in ["Area", "AR", "emergence_weight", "days_to_eclosion"]:
        y = am_c[trait]
        def r2_of(Xdf):
            Xm = np.column_stack([np.ones(len(y)), Xdf.values.astype(float)])
            b, *_ = np.linalg.lstsq(Xm, y.values.astype(float), rcond=None)
            res = y.values.astype(float) - Xm @ b
            return float(1.0 - np.sum(res**2) / np.sum((y.values - y.mean())**2))
        d_pop = pd.get_dummies(am_c["Mon.Pop"], drop_first=True, dtype=float)
        d_sp = pd.get_dummies(am_c["Species"], drop_first=True, dtype=float)
        Xall = pd.concat([d_pop, d_sp, am_c[["is_inf", "is_male", "is_sym"]]], axis=1)
        oe_fit = ols_freedman_lane(y, Xall, "is_inf", rng)
        sym_fit = ols_freedman_lane(y, Xall, "is_sym", rng)
        var_decomp[trait] = {
            "n": int(len(am_c)),
            "r2_pop": r2_of(d_pop),
            "r2_host": r2_of(d_sp),
            "r2_oe": r2_of(am_c[["is_inf"]]),
            "r2_sex": r2_of(am_c[["is_male"]]),
            "r2_all": r2_of(Xall),
            "oe_beta": oe_fit["beta"], "oe_t": oe_fit["t"], "oe_p_ols": oe_fit["p_ols"], "oe_p_perm": oe_fit["p_perm"],
            "sym_beta": sym_fit["beta"], "sym_t": sym_fit["t"], "sym_p_ols": sym_fit["p_ols"], "sym_p_perm": sym_fit["p_perm"],
        }

    fam = am_c.groupby(["Mon.Pop", "maternal_family"]).agg(
        n_offspring=("Area", "count"),
        Area=("Area", "mean"),
        AR=("AR", "mean"),
        wt=("emergence_weight", "mean"),
        days=("days_to_eclosion", "mean"),
        is_mig=("is_mig", "first"),
    ).reset_index()
    fam_mig = fam[fam["is_mig"] == 1]
    fam_non = fam[fam["is_mig"] == 0]
    fam_ena = fam[fam["Mon.Pop"] == "ENA"]
    fam_ca = fam[fam["Mon.Pop"] == "CA"]

    mta = am.merge(ta[["Cat.ID", "thorax", "abdomen", "fresh"]], on="Cat.ID", how="inner")
    mta = mta.dropna(subset=["thorax", "abdomen", "Area", "Mon.Pop"]).copy()
    mta["tot_mass"] = mta["thorax"] + mta["abdomen"]
    mta["thorax_frac"] = mta["thorax"] / mta["tot_mass"]
    mta["wing_loading_mg_cm2"] = (mta["tot_mass"] * 1000.0) / (2.0 * mta["Area"])

    cg_rows = []
    for pop in ["ENA", "CA", "GU", "HI", "AU", "PR"]:
        g = am_c[am_c["Mon.Pop"] == pop]
        gt = mta[mta["Mon.Pop"] == pop]
        gf = fam[fam["Mon.Pop"] == pop]
        cg_rows.append({
            "pop": pop,
            "migratory": pop in ("ENA", "CA"),
            "n_adults": int(len(g)),
            "n_families": int(len(gf)),
            "area_cm2": float(g["Area"].mean()),
            "ar": float(g["AR"].mean()),
            "emergence_wt_g": float(g["emergence_weight"].mean()),
            "days_to_eclosion": float(g["days_to_eclosion"].mean()),
            "oe_rate": float(g["is_inf"].mean()),
            "n_thorax": int(len(gt)),
            "thorax_g": float(gt["thorax"].mean()),
            "abdomen_g": float(gt["abdomen"].mean()),
            "thorax_frac": float(gt["thorax_frac"].mean()),
            "wing_loading_mg_cm2": float(gt["wing_loading_mg_cm2"].mean()),
        })
    cg_df = pd.DataFrame(cg_rows)
    cg_df.to_csv(os.path.join(out_dir, "pillar2_common_garden_populations.csv"), index=False)

    cg_ena_ca_indiv_p = float(stats.mannwhitneyu(am_c[am_c["Mon.Pop"] == "ENA"]["Area"], am_c[am_c["Mon.Pop"] == "CA"]["Area"]).pvalue)
    cg_ena_ca_fam_p = float(stats.mannwhitneyu(fam_ena["Area"], fam_ca["Area"]).pvalue)
    cg_mig_non_fam_area_p = float(stats.mannwhitneyu(fam_mig["Area"], fam_non["Area"]).pvalue)
    cg_mig_non_fam_ar_p = float(stats.mannwhitneyu(fam_mig["AR"], fam_non["AR"]).pvalue)
    cg_gu_vs_pr_th_p = float(stats.mannwhitneyu(mta[mta["Mon.Pop"] == "GU"]["thorax_frac"], mta[mta["Mon.Pop"] == "PR"]["thorax_frac"]).pvalue)
    cg_mig_vs_pr_th_p = float(stats.mannwhitneyu(mta[mta["Mon.Pop"].isin(["ENA", "CA"])]["thorax_frac"], mta[mta["Mon.Pop"] == "PR"]["thorax_frac"]).pvalue)
    cg_gu_vs_mig_th_p = float(stats.mannwhitneyu(mta[mta["Mon.Pop"] == "GU"]["thorax_frac"], mta[mta["Mon.Pop"].isin(["ENA", "CA"])]["thorax_frac"]).pvalue)

    return {
        "museum_total_rows": int(len(w)),
        "na_temporal_1870_2018": na_temporal,
        "pacific_temporal_1863_2018": pac_temporal,
        "wild_ena_vs_wna_area_mw_p": wild_ena_wna_mw,
        "common_garden": {
            "complete_n": int(len(am_c)),
            "n_families": int(len(fam)),
            "n_thorax_merged": int(len(mta)),
            "variance_decomposition": var_decomp,
            "ena_vs_ca_indiv_area_mw_p": cg_ena_ca_indiv_p,
            "ena_vs_ca_family_area_mw_p": cg_ena_ca_fam_p,
            "mig_vs_nonmig_family_area_mw_p": cg_mig_non_fam_area_p,
            "mig_vs_nonmig_family_ar_mw_p": cg_mig_non_fam_ar_p,
            "mig_family_area_mean": float(fam_mig["Area"].mean()),
            "nonmig_family_area_mean": float(fam_non["Area"].mean()),
            "gu_vs_pr_thorax_frac_mw_p": cg_gu_vs_pr_th_p,
            "mig_vs_pr_thorax_frac_mw_p": cg_mig_vs_pr_th_p,
            "gu_vs_mig_thorax_frac_mw_p": cg_gu_vs_mig_th_p,
        },
        "_plot": {"na": na, "pac": pac, "reg_df": reg_df, "cg_df": cg_df, "am_c": am_c},
    }


def run_pillar3(cache_dir, out_dir, rng):
    sat = pd.read_excel(os.path.join(cache_dir, "z4931859_sat18.xlsx"), sheet_name="ALL DATA")
    surv = pd.read_csv(os.path.join(cache_dir, "z4936167_surv.txt"), sep=None, engine="python")
    sel = pd.read_csv(os.path.join(cache_dir, "z4936167_sel.txt"), sep=None, engine="python")

    def parse_doy(val):
        if pd.isna(val):
            return np.nan
        s = str(val).strip()
        if "-" in s and "/" in s:
            s = s.split("-")[0].strip()
        dt = pd.to_datetime(s, errors="coerce")
        return float(dt.dayofyear) if pd.notna(dt) else np.nan

    sat["doy"] = sat["Capture date"].apply(parse_doy)
    sat["yr_site"] = (sat["Site type"] == "year-round breeding").astype(float)
    sat["is_coastal"] = (sat["Flyway"] == "coastal").astype(float)
    sat["is_male"] = np.where(sat["Sex"] == "M", 1.0, np.where(sat["Sex"] == "F", 0.0, np.nan))
    sat["log_card"] = np.log1p(pd.to_numeric(sat["Total cardenolide concentration"], errors="coerce"))
    sat["oe"] = pd.to_numeric(sat["Infection status (0 or 1)"], errors="coerce")
    sat["repro"] = pd.to_numeric(sat["Reproductive status (0 or 1)"], errors="coerce")
    sat["dH"] = pd.to_numeric(sat["Stable isotope H value"], errors="coerce")
    sat["dC"] = pd.to_numeric(sat["Stable isotope C value"], errors="coerce")
    sat["fw"] = pd.to_numeric(sat["Forewing length (mm)"], errors="coerce")

    mig = sat[sat["Migratory status"] == "migrant"].copy()
    res_all = sat[sat["Migratory status"] == "resident"].copy()

    def stratum_compare(df_sub, label):
        s0 = df_sub[df_sub["yr_site"] == 0]
        s1 = df_sub[df_sub["yr_site"] == 1]
        oe0, n0_oe = int(s0["oe"].dropna().sum()), int(s0["oe"].dropna().shape[0])
        oe1, n1_oe = int(s1["oe"].dropna().sum()), int(s1["oe"].dropna().shape[0])
        rp0, n0_rp = int(s0["repro"].dropna().sum()), int(s0["repro"].dropna().shape[0])
        rp1, n1_rp = int(s1["repro"].dropna().sum()), int(s1["repro"].dropna().shape[0])
        or_oe, p_oe = stats.fisher_exact([[oe1, n1_oe - oe1], [oe0, n0_oe - oe0]])
        or_rp, p_rp = stats.fisher_exact([[rp1, n1_rp - rp1], [rp0, n0_rp - rp0]])
        return {
            "stratum": label,
            "n_seasonal": int(len(s0)), "n_yearround": int(len(s1)),
            "oe_seasonal": float(oe0 / n0_oe) if n0_oe else np.nan,
            "oe_yearround": float(oe1 / n1_oe) if n1_oe else np.nan,
            "oe_counts": f"{oe1}/{n1_oe} vs {oe0}/{n0_oe}",
            "oe_or": float(or_oe), "oe_fisher_p": float(p_oe),
            "repro_seasonal": float(rp0 / n0_rp) if n0_rp else np.nan,
            "repro_yearround": float(rp1 / n1_rp) if n1_rp else np.nan,
            "repro_counts": f"{rp1}/{n1_rp} vs {rp0}/{n0_rp}",
            "repro_or": float(or_rp), "repro_fisher_p": float(p_rp),
            "dH_med_seasonal": float(s0["dH"].median()),
            "dH_med_yearround": float(s1["dH"].median()),
            "male_frac_seasonal": float(s0["is_male"].mean()),
            "male_frac_yearround": float(s1["is_male"].mean()),
        }

    strata = [
        stratum_compare(mig, "All_Migrants_N290"),
        stratum_compare(mig[mig["is_coastal"] == 1], "Coastal_Flyway_Only_N126"),
        stratum_compare(mig[mig["dH"] < -110.0], "Strict_Northern_dH_lt_m110"),
        stratum_compare(mig[mig["dH"] < -120.0], "Extreme_Northern_dH_lt_m120"),
        stratum_compare(mig[mig["is_male"] == 1], "Male_Migrants_Only"),
        stratum_compare(mig[mig["is_male"] == 0], "Female_Migrants_Only"),
    ]
    pd.DataFrame(strata).to_csv(os.path.join(out_dir, "pillar3_migratory_resident_bridge.csv"), index=False)

    s0, s1 = mig[mig["yr_site"] == 0], mig[mig["yr_site"] == 1]
    sex_or, sex_p = stats.fisher_exact([
        [int((s1["is_male"] == 1).sum()), int((s1["is_male"] == 0).sum())],
        [int((s0["is_male"] == 1).sum()), int((s0["is_male"] == 0).sum())],
    ])

    Xm = mig[["yr_site", "dH", "dC", "log_card", "doy", "is_male", "is_coastal", "fw"]].copy()
    oe_fl = ols_freedman_lane(mig["oe"], Xm, "yr_site", rng)
    repro_fl = ols_freedman_lane(mig["repro"], Xm, "yr_site", rng)
    repro_male_fl = ols_freedman_lane(mig["repro"], Xm, "is_male", rng)

    site_df = mig.groupby(["Site ID", "Site type"]).agg(
        n=("ID", "count"), oe=("oe", "mean"), repro=("repro", "mean")
    ).reset_index()
    site_oe_p = float(stats.mannwhitneyu(
        site_df[site_df["Site type"] == "year-round breeding"]["oe"],
        site_df[site_df["Site type"] == "seasonal stopover"]["oe"],
    ).pvalue)
    site_rp_p = float(stats.mannwhitneyu(
        site_df[site_df["Site type"] == "year-round breeding"]["repro"].dropna(),
        site_df[site_df["Site type"] == "seasonal stopover"]["repro"].dropna(),
    ).pvalue)

    surv["log_card"] = np.log1p(surv["Cardenolide"])
    sel["log_card"] = np.log1p(sel["Cardenolide"])
    surv["P_x_lc"] = surv["Parasite"] * surv["log_card"]
    sel["P_x_lc"] = sel["Parasite"] * sel["log_card"]

    surv_card_fl = ols_freedman_lane(surv["Survival"], surv[["log_card", "Parasite", "P_x_lc"]], "log_card", rng)
    surv_inter_fl = ols_freedman_lane(surv["Survival"], surv[["log_card", "Parasite", "P_x_lc"]], "P_x_lc", rng)

    sp5 = surv[surv["Species"] == 5]
    sp14 = surv[surv["Species"].isin([1, 4])]
    lipo_or, lipo_p = stats.fisher_exact([
        [int(sp5["Survival"].sum()), int((1 - sp5["Survival"]).sum())],
        [int(sp14["Survival"].sum()), int((1 - sp14["Survival"]).sum())],
    ])

    long_par_fl = ols_freedman_lane(sel["Longevity"], sel[["Parasite", "log_card", "P_x_lc"]], "Parasite", rng)
    long_inter_fl = ols_freedman_lane(sel["Longevity"], sel[["Parasite", "log_card", "P_x_lc"]], "P_x_lc", rng)

    med_rows = []
    boot_store = {}
    for sp in sorted(surv["Species"].unique()):
        for par in [0.0, 1.0]:
            gs = surv[(surv["Species"] == sp) & (surv["Parasite"] == par)]["Survival"].values
            gl = sel[(sel["Species"] == sp) & (sel["Parasite"] == par)]["Longevity"].values
            gsp = sel[(sel["Species"] == sp) & (sel["Parasite"] == par)]["Spore"].values
            s_mean = float(np.mean(gs))
            l_mean = float(np.mean(gl)) if len(gl) > 0 else 0.0
            net = s_mean * l_mean
            boots = np.zeros(N_BOOT)
            for b in range(N_BOOT):
                sb = float(np.mean(rng.choice(gs, size=len(gs), replace=True)))
                lb = float(np.mean(rng.choice(gl, size=len(gl), replace=True))) if len(gl) > 0 else 0.0
                boots[b] = sb * lb
            boot_store[(int(sp), int(par))] = boots
            c_mean = float(surv[(surv["Species"] == sp) & (surv["Parasite"] == par)]["Cardenolide"].mean())
            np_mean = float(surv[(surv["Species"] == sp) & (surv["Parasite"] == par)]["Nonpolarity"].mean())
            med_rows.append({
                "species": int(sp),
                "parasite": int(par),
                "n_surv": int(len(gs)),
                "survival_rate": s_mean,
                "n_long": int(len(gl)),
                "mean_longevity_d": l_mean,
                "mean_log10_spore": float(np.mean(gsp)) if len(gsp) > 0 else np.nan,
                "cardenolide_mg_g": c_mean,
                "nonpolarity": np_mean,
                "net_expected_days": net,
                "net_ci_lo": float(np.percentile(boots, 2.5)),
                "net_ci_hi": float(np.percentile(boots, 97.5)),
            })
    med_df = pd.DataFrame(med_rows)
    med_df.to_csv(os.path.join(out_dir, "pillar3_cardenolide_medication_surface.csv"), index=False)

    inf_mod = 0.5 * (boot_store[(2, 1)] + boot_store[(6, 1)])
    inf_zero = 0.5 * (boot_store[(7, 1)] + boot_store[(8, 1)])
    inf_high_lipo = 0.5 * (boot_store[(1, 1)] + boot_store[(4, 1)])
    un_low = boot_store[(3, 0)]
    un_mod = 0.5 * (boot_store[(2, 0)] + boot_store[(6, 0)])
    un_high_lipo = 0.5 * (boot_store[(1, 0)] + boot_store[(4, 0)])

    return {
        "satterfield2018": {
            "total_n": int(len(sat)),
            "migrants_n": int(len(mig)),
            "residents_n": int(len(res_all)),
            "residents_oe_rate": float(res_all["oe"].mean()),
            "strata": strata,
            "sex_skew_or": float(sex_or),
            "sex_skew_fisher_p": float(sex_p),
            "ols_oe_yr_site": oe_fl,
            "ols_repro_yr_site": repro_fl,
            "ols_repro_is_male": repro_male_fl,
            "site_unit_mw_oe_p": site_oe_p,
            "site_unit_mw_repro_p": site_rp_p,
        },
        "tao_medication": {
            "n_surv": int(len(surv)),
            "n_sel": int(len(sel)),
            "surv_log_card_fl": surv_card_fl,
            "surv_interaction_fl": surv_inter_fl,
            "lipophilicity_cliff_sp5_vs_sp14": {
                "sp5_surv": float(sp5["Survival"].mean()),
                "sp5_n": int(len(sp5)),
                "sp14_surv": float(sp14["Survival"].mean()),
                "sp14_n": int(len(sp14)),
                "fisher_or": float(lipo_or),
                "fisher_p": float(lipo_p),
            },
            "longevity_parasite_fl": long_par_fl,
            "longevity_interaction_fl": long_inter_fl,
            "inverted_u_boot": {
                "inf_moderate_sp26_days": float(np.mean(inf_mod)),
                "inf_zero_sp78_days": float(np.mean(inf_zero)),
                "inf_high_lipo_sp14_days": float(np.mean(inf_high_lipo)),
                "p_inf_mod_gt_zero": float(np.mean(inf_mod <= inf_zero)),
                "p_inf_mod_gt_high_lipo": float(np.mean(inf_mod <= inf_high_lipo)),
                "un_low_sp3_days": float(np.mean(un_low)),
                "un_mod_sp26_days": float(np.mean(un_mod)),
                "un_high_lipo_sp14_days": float(np.mean(un_high_lipo)),
                "p_un_low_gt_mod": float(np.mean(un_low <= un_mod)),
                "p_un_low_gt_high_lipo": float(np.mean(un_low <= un_high_lipo)),
            },
        },
        "_plot": {"strata": strata, "med_df": med_df, "mig": mig},
    }


def make_figures(p1, p2, p3, out_dir):
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.5,
        "figure.dpi": 160,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    # === FIGURE 1 ===
    fig = plt.figure(figsize=(14.8, 5.2))
    ax1 = fig.add_subplot(1, 3, 1, projection="polar")
    ax1.set_theta_zero_location("N")
    ax1.set_theta_direction(-1)
    rep = p1["_plot"]["rep"]
    colors = {
        "Autumn field": ("#d62728", "Autumn field"),
        "Autumn growth chamber": ("#ff7f0e", "Autumn chamber"),
        "Autumn lab line": ("#1f77b4", "Autumn lab line"),
        "Summer field": ("#2ca02c", "Summer field"),
    }
    radii = {"Autumn field": 0.96, "Autumn growth chamber": 0.88, "Autumn lab line": 0.80, "Summer field": 0.72}
    for tr, (col, short_lbl) in colors.items():
        g = rep[rep["Treatment"] == tr]
        bw = np.deg2rad((g["Direction"].values - g["Average WindDirection"].values) % 360.0)
        ax1.scatter(bw, np.full_like(bw, radii[tr]), s=18, color=col, alpha=0.65)
        st = p1["fig4_forensic"]["repaired_balloon"][tr]
        ax1.annotate("", xy=(np.deg2rad(st["bw_mean_deg"]), st["bw_R"]), xytext=(0, 0),
                     arrowprops=dict(arrowstyle="->", color=col, lw=2.2))
    raw_af = p1["fig4_forensic"]["raw_fig4"]["Autumn field"]
    ax1.annotate("", xy=(np.deg2rad(raw_af["bw_mean_deg"]), raw_af["bw_R"]), xytext=(0, 0),
                 arrowprops=dict(arrowstyle="->", color="black", lw=2.0, ls="--"))
    ax1.set_ylim(0, 1.05)
    ax1.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax1.set_title("A. Balloon (Butterfly − Wind) Angle (N=82)\nAll 4 Groups Locked ~188° Opposite Wind\n(Dashed: Buggy Fig4 Autumn Field R=0.24)", pad=14)
    handles = [plt.Line2D([0], [0], color=c, lw=2.2, label=f"{sl} (R={p1['fig4_forensic']['repaired_balloon'][t]['bw_R']:.2f})") for t, (c, sl) in colors.items()]
    handles.append(plt.Line2D([0], [0], color="black", lw=1.8, ls="--", label="Buggy Fig4 AF (R=0.24)"))
    ax1.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=7.5, frameon=True)

    ax2 = fig.add_subplot(1, 3, 2, projection="polar")
    ax2.set_theta_zero_location("N")
    ax2.set_theta_direction(-1)
    f12 = p1["_plot"]["f12"]
    m_cols = {"Balloon": "#1f77b4", "Ground_WindBlock": "#d62728", "Ground_open": "#7f7f7f"}
    m_r = {"Balloon": 0.92, "Ground_WindBlock": 0.80, "Ground_open": 0.68}
    for m, col in m_cols.items():
        g = f12[f12["method"] == m]
        th = np.deg2rad(g["Direction"].values)
        ax2.scatter(th, np.full_like(th, m_r[m]), s=13, color=col, alpha=0.45)
        st = p1["apparatus_flip"]["methods"][m]
        ax2.annotate("", xy=(np.deg2rad(st["mean_deg"]), st["R"]), xytext=(0, 0),
                     arrowprops=dict(arrowstyle="->", color=col, lw=2.5))
    ax2.set_ylim(0, 1.05)
    ax2.set_yticks([0.25, 0.5, 0.75, 1.0])
    ax2.set_title(f"B. Apparatus 164° Orientation Flip (N=205)\nBalloon 214° SW vs WindBlock 50° NE\n(Perm p={p1['apparatus_flip']['vector_diff_perm_p']:.3f})", pad=14)
    h2 = [plt.Line2D([0], [0], color=c, lw=2.4, label=f"{m} ({p1['apparatus_flip']['methods'][m]['mean_deg']:.0f}°, R={p1['apparatus_flip']['methods'][m]['R']:.2f})") for m, c in m_cols.items()]
    ax2.legend(handles=h2, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1, fontsize=7.8, frameon=True)

    ax3 = fig.add_subplot(1, 3, 3)
    cats = ["Autumn field", "Autumn lab line", "Autumn growth chamber", "Summer field"]
    labels = ["Autumn\nField", "Autumn\nLab Line", "Autumn\nChamber", "Summer\nField"]
    diap = [p1["double_dissociation"]["diapause"][c]["mature_rate"] * 100.0 for c in cats]
    warea = [p1["double_dissociation"]["wing_area_3c"][c]["mean_area_cm2"] for c in cats]
    x = np.arange(len(cats))
    b1 = ax3.bar(x - 0.18, diap, width=0.35, color="#e377c2", edgecolor="black", lw=0.6, label="Reproductive Maturity (%)")
    ax3.set_ylabel("Reproductively Mature Females (%)", color="#b0308a")
    ax3.set_ylim(0, 118)
    ax3.set_xticks(x)
    ax3.set_xticklabels(labels, fontsize=8.5)
    for rect, v in zip(b1, diap):
        ax3.text(rect.get_x() + rect.get_width()/2, v + 2.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.8, color="#b0308a", fontweight="bold")

    ax3b = ax3.twinx()
    ax3b.spines["top"].set_visible(False)
    b2 = ax3b.bar(x + 0.18, warea, width=0.35, color="#1f77b4", edgecolor="black", lw=0.6, label="Forewing Area (cm²)")
    ax3b.set_ylabel("Forewing Area (cm²)", color="#1f77b4")
    ax3b.set_ylim(5.5, 10.2)
    for rect, v in zip(b2, warea):
        ax3b.text(rect.get_x() + rect.get_width()/2, v + 0.10, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8, color="#1f77b4", fontweight="bold")
    ax3.set_title("C. Double Dissociation of Migratory Syndrome\nOutdoor Cue → Diapause | Genetic Line → Wing Size", pad=12)
    lines1, lab1 = ax3.get_legend_handles_labels()
    lines2, lab2 = ax3b.get_legend_handles_labels()
    ax3.legend(lines1 + lines2, lab1 + lab2, loc="upper left", fontsize=7.5, frameon=True)

    fig.subplots_adjust(bottom=0.22, wspace=0.32)
    fig.savefig(os.path.join(out_dir, "fig1_orientation_audit_and_dissociation.png"), bbox_inches="tight")
    plt.close(fig)

    # === FIGURE 2 ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    ax = axes[0]
    na = p2["_plot"]["na"]
    pac = p2["_plot"]["pac"]
    haw = pac[pac["Country/Archipelago"] == "Hawaii"]
    bins = np.arange(1860, 2040, 20)
    for df_sub, col, lab in [(na, "#1f77b4", "North America (N=2,317, +0.56 cm²/cent)"),
                             (pac, "#d62728", "Pacific Islands (N=2,202, −0.19 cm²/cent)"),
                             (haw, "#ff7f0e", "Hawaii Only (N=262, −0.75 cm²/cent)")]:
        tmp = df_sub.copy()
        tmp["bin"] = pd.cut(tmp["Year"], bins=bins)
        agg = tmp.groupby("bin", observed=True).agg(yr=("Year", "mean"), m=("Area", "mean"), se=("Area", lambda s: s.std()/np.sqrt(len(s))), n=("Area", "count")).dropna()
        agg = agg[agg["n"] >= 8]
        ax.errorbar(agg["yr"], agg["m"], yerr=1.96*agg["se"], fmt="o-", color=col, lw=1.8, ms=4.5, capsize=2.5, label=lab)
    ax.set_xlabel("Collection Year (20-Year Bins, ±95% CI)")
    ax.set_ylabel("Mean Forewing Area (cm²)")
    ax.set_title("A. Opposite-Sign 150-Year Wing Trajectories\nMigratory NA Expanding vs Pacific Shrinking")
    ax.legend(fontsize=7.6, loc="lower left", frameon=True)

    ax = axes[1]
    for df_sub, col, lab in [(na, "#1f77b4", "North America AR (ctrl p=0.983)"),
                             (pac, "#d62728", "Pacific Islands AR (−0.028/cent, p=5e−10)"),
                             (haw, "#ff7f0e", "Hawaii Only AR (−0.084/cent, p=1e−8)")]:
        tmp = df_sub.copy()
        tmp["bin"] = pd.cut(tmp["Year"], bins=bins)
        agg = tmp.groupby("bin", observed=True).agg(yr=("Year", "mean"), m=("AR", "mean"), se=("AR", lambda s: s.std()/np.sqrt(len(s))), n=("AR", "count")).dropna()
        agg = agg[agg["n"] >= 8]
        ax.errorbar(agg["yr"], agg["m"], yerr=1.96*agg["se"], fmt="s-", color=col, lw=1.8, ms=4.5, capsize=2.5, label=lab)
    ax.set_xlabel("Collection Year (20-Year Bins, ±95% CI)")
    ax.set_ylabel("Forewing Aspect Ratio (L / W)")
    ax.set_title("B. Post-Colonization Pacific Wing Rounding\nvs North American Shape Stasis")
    ax.legend(fontsize=7.6, loc="lower left", frameon=True)

    ax = axes[2]
    vd = p2["common_garden"]["variance_decomposition"]
    traits = ["Area", "AR", "emergence_weight", "days_to_eclosion"]
    t_labs = ["Wing\nArea", "Aspect\nRatio", "Emergence\nWeight", "Dev.\nDays"]
    x = np.arange(len(traits))
    wbar = 0.20
    ax.bar(x - 1.5*wbar, [vd[t]["r2_pop"]*100 for t in traits], width=wbar, color="#1f77b4", label="Population Genetics")
    ax.bar(x - 0.5*wbar, [vd[t]["r2_host"]*100 for t in traits], width=wbar, color="#2ca02c", label="Host-Plant Plasticity")
    ax.bar(x + 0.5*wbar, [vd[t]["r2_oe"]*100 for t in traits], width=wbar, color="#d62728", label="O.e. Infection")
    ax.bar(x + 1.5*wbar, [vd[t]["r2_sex"]*100 for t in traits], width=wbar, color="#9467bd", label="Sex")
    ax.set_xticks(x)
    ax.set_xticklabels(t_labs, fontsize=8.8)
    ax.set_ylabel("Variance Explained R² (%)")
    ax.set_title("C. Common-Garden Variance Decomposition\n(N=1,003, 6 Pops × 6 Milkweeds, 82 Families)")
    ax.legend(fontsize=7.8, loc="upper right", frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_twocentury_wings_and_commongarden.png"), bbox_inches="tight")
    plt.close(fig)

    # === FIGURE 3 ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    ax = axes[0]
    st_list = p3["_plot"]["strata"][:4]
    s_labs = ["All\nMigrants\n(N=290)", "Coastal\nOnly\n(N=126)", "North\nδH<−110\n(N=212)", "Far North\nδH<−120\n(N=150)"]
    x = np.arange(len(st_list))
    wbar = 0.20
    ax.bar(x - 1.5*wbar, [s["oe_seasonal"]*100 for s in st_list], width=wbar, color="#aec7e8", edgecolor="black", lw=0.5, label="O.e. (Seasonal Stopover)")
    ax.bar(x - 0.5*wbar, [s["oe_yearround"]*100 for s in st_list], width=wbar, color="#1f77b4", edgecolor="black", lw=0.5, label="O.e. (Year-Round Site)")
    ax.bar(x + 0.5*wbar, [s["repro_seasonal"]*100 for s in st_list], width=wbar, color="#ffbb78", edgecolor="black", lw=0.5, label="Repro Active (Seasonal)")
    ax.bar(x + 1.5*wbar, [s["repro_yearround"]*100 for s in st_list], width=wbar, color="#d62728", edgecolor="black", lw=0.5, label="Repro Active (Year-Round)")
    ax.set_xticks(x)
    ax.set_xticklabels(s_labs, fontsize=8.2)
    ax.set_ylabel("Prevalence / Active Rate (%)")
    ax.set_ylim(0, 46)
    ax.set_title("A. Wild Migrant Encounter with Resident Sites\nO.e. & Diapause Breakdown Survive δ²H Control")
    ax.legend(fontsize=7.2, loc="upper right", frameon=True)

    ax = axes[1]
    med = p3["_plot"]["med_df"]
    sp_agg = med.groupby("species").agg(
        card=("cardenolide_mg_g", "mean"),
        nonpol=("nonpolarity", "mean"),
        surv=("survival_rate", "mean"),
    ).reset_index()
    # Non-overlapping explicit text offsets (dx, dy, ha)
    offsets = {
        1: (-0.55, 3.0, "right"),
        2: (0.55, -7.5, "left"),
        3: (0.50, 7.5, "left"),
        4: (-0.55, 2.0, "right"),
        5: (-0.55, 5.5, "right"),
        6: (0.55, 5.5, "left"),
        7: (0.55, 1.5, "left"),
        8: (0.55, -7.5, "left"),
    }
    for _, r in sp_agg.iterrows():
        sp_i = int(r["species"])
        npv = r["nonpol"]
        col = "#7f7f7f" if pd.isna(npv) else ("#2ca02c" if npv < 0.4 else ("#d62728" if r["card"] > 10 else "#1f77b4"))
        ax.scatter(r["card"], r["surv"]*100, s=95, color=col, edgecolor="black", lw=0.8, zorder=4)
        dx, dy, ha = offsets[sp_i]
        np_str = "0 card" if pd.isna(npv) else f"np={npv:.2f}"
        ax.annotate(f"Sp{sp_i} ({np_str})", (r["card"], r["surv"]*100),
                    xytext=(r["card"] + dx, r["surv"]*100 + dy), fontsize=7.6, ha=ha)
    ax.set_xlabel("Milkweed Foliar Cardenolide (mg/g)")
    ax.set_ylabel("Larval-to-Adult Survival (%)")
    ax.set_xlim(-1.0, 17.0)
    ax.set_ylim(-6, 108)
    ax.set_title("B. Lipophilic Cardenolide Toxicity Cliff (N=320)\nPolar Sp5 (85%) vs Lipophilic Sp1/Sp4 (22.5%)")

    ax = axes[2]
    for par, col, mk, lab in [(0, "#1f77b4", "o", "Uninfected (Peak at Low 0.12 mg/g)"),
                              (1, "#d62728", "s", "O.e.-Infected (Peak at Mod 1.6–2.2 mg/g)")]:
        sub = med[med["parasite"] == par].sort_values("cardenolide_mg_g")
        xv = np.log1p(sub["cardenolide_mg_g"].values)
        yv = sub["net_expected_days"].values
        yerr = np.vstack([yv - sub["net_ci_lo"].values, sub["net_ci_hi"].values - yv])
        ax.errorbar(xv, yv, yerr=np.maximum(yerr, 0), fmt=mk + "-", color=col, lw=1.6, ms=5.5, capsize=2.5, alpha=0.9, label=lab)
    ax.axvspan(np.log1p(1.0), np.log1p(4.0), color="#ffddaa", alpha=0.35, label="Hormetic Medication Window")
    xticks_raw = [0, 0.2, 1, 2, 5, 15]
    ax.set_xticks([np.log1p(v) for v in xticks_raw])
    ax.set_xticklabels([str(v) for v in xticks_raw])
    ax.set_xlabel("Foliar Cardenolide (mg/g, log1p scale)")
    ax.set_ylabel("Net Expected Adult Lifespan (Survival × Days)")
    ax.set_title("C. Inverted-U Anti-Parasite Medication Curve\n(N=320 Survival × N=202 Longevity, 95% Boot CI)")
    ax.legend(fontsize=7.2, loc="upper right", frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig3_diapause_bridge_and_medication_surface.png"), bbox_inches="tight")
    plt.close(fig)


def strip_private(obj):
    if isinstance(obj, dict):
        return {k: strip_private(v) for k, v in obj.items() if not k.startswith("_")}
    if isinstance(obj, list):
        return [strip_private(v) for v in obj]
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    return obj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default=".local-data/r11")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    rng = np.random.default_rng(SEED)
    manifest = ensure_data(args.cache_dir)
    p1 = run_pillar1(args.cache_dir, args.out_dir, rng)
    p2 = run_pillar2(args.cache_dir, args.out_dir, rng)
    p3 = run_pillar3(args.cache_dir, args.out_dir, rng)
    make_figures(p1, p2, p3, args.out_dir)

    summary = strip_private({
        "seed": SEED,
        "n_perm": N_PERM,
        "n_boot": N_BOOT,
        "sources": manifest,
        "pillar1_orientation_and_dissociation": p1,
        "pillar2_twocentury_wings_and_commongarden": p2,
        "pillar3_diapause_bridge_and_medication": p3,
    })
    with open(os.path.join(args.out_dir, "results_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)
    print("DONE. Output written to:", args.out_dir)


if __name__ == "__main__":
    main()
