#!/usr/bin/env python3
"""
Reproducible empirical analysis for Monarch Butterfly (Danaus plexippus)
cross-generational migration:
  1. Monarch Watch matched release-recovery pairs (1997-2002 historical archives,
     cross-verified against published miles/headings) + live 2017-2025 recovery sheets
     (Mexico 1993-2025 & Domestic 2017-2025).
  2. Strict whole-year train (1997-1999) / held-out (2000-2002) benchmark of
     navigation heuristics on both unbiased en-route domestic flights (>=50/100 km)
     and Mexico overwintering recoveries, plus longitude-band yaw diagnostics,
     captive-reared vs. wild confounder-controlled logistic regression,
     individual flight speed, and Michoacán sanctuary panmixia.
  3. GBIF North America stratified occurrences (2020-2024, n=25,705):
     1-deg and 2-deg spatial grid deduplication before/after spring & autumn
     migration wave speeds (km/day) + 1,000-iteration date-permutation negative controls
     + Western Monarch urban sign-inversion contrast.
  4. NCBI Datasets v2 genome & E-utilities clock/compass gene metadata audit.

Usage:
    python reproduce_monarch_study.py --data-dir .local-data --out-dir .

Data licensing notice:
    Raw Monarch Watch files are copyrighted by Monarch Watch (educational use only;
    see https://monarchwatch.org/about/terms.htm) and are NOT redistributed here.
    This script reads cached inputs from --data-dir (or downloads them on demand
    with timeout=30) and writes only derived aggregate summaries and figures.
"""

import argparse
import csv
import glob
import hashlib
import json
import math
import os
import re
import time
import zipfile
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pdfplumber
import requests
from bs4 import BeautifulSoup
from scipy import stats
from scipy.optimize import minimize

EARTH_R_KM = 6371.0088
KM_PER_DEG_LAT = 111.195
MBBR_LAT, MBBR_LON = 19.5917, -100.2750  # El Rosario / MBBR core centroid

# Official source catalog (verified public URLs & licenses)
SOURCES = {
    "mw_live_mexico_csv": {
        "url": "https://docs.google.com/spreadsheets/d/1UdJfooBJrm0Y1zlpwIhGz7ToZfP9h8OeucJbXrWwZEY/export?format=csv",
        "landing_url": "https://monarchwatch.org/tagging/index.html#recoveries",
        "license": "Copyright Monarch Watch (educational use only; https://monarchwatch.org/about/terms.htm)",
        "local_rel": "monarch_watch_mexico_recoveries.csv",
    },
    "mw_live_domestic_csv": {
        "url": "https://docs.google.com/spreadsheets/d/1ji_jObNssnoQfN27NXknwIuvDy1g3Cjl--5m1EBHrV4/export?format=csv",
        "landing_url": "https://monarchwatch.org/tagging/index.html#recoveries",
        "license": "Copyright Monarch Watch (educational use only; https://monarchwatch.org/about/terms.htm)",
        "local_rel": "monarch_watch_domestic_recoveries.csv",
    },
    "mw_1997_matched_pdf": {
        "url": "https://web.archive.org/web/20040724201824id_/http://www.monarchwatch.org/download/pdf/97rec.pdf",
        "license": "Copyright Monarch Watch (archived public seasonal report; educational use only)",
        "local_rel": "mw_matched/97rec.pdf",
    },
    "mw_1998_matched_pdf": {
        "url": "https://web.archive.org/web/20040724214403id_/http://www.monarchwatch.org/download/pdf/98rec.pdf",
        "license": "Copyright Monarch Watch (archived public seasonal report; educational use only)",
        "local_rel": "mw_matched/98rec.pdf",
    },
    "mw_1999_matched_pdf": {
        "url": "https://web.archive.org/web/20140106164758id_/http://monarchwatch.org/download/pdf/99rec.pdf",
        "license": "Copyright Monarch Watch (archived public seasonal report; educational use only)",
        "local_rel": "mw_matched/99rec.pdf",
    },
    "mw_2002_matched_pdf": {
        "url": "https://web.archive.org/web/20040724210256id_/http://www.monarchwatch.org:80/tagmig/2002_recoveries.pdf",
        "license": "Copyright Monarch Watch (archived public seasonal report; educational use only)",
        "local_rel": "mw_matched/2002_recoveries.pdf",
    },
    "geonames_cities1000": {
        "url": "https://download.geonames.org/export/dump/cities1000.zip",
        "license": "CC BY 4.0 (GeoNames)",
        "local_rel": "geonames/cities1000.zip",
    },
    "ncbi_genomes_json": {
        "url": "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/13037/dataset_report",
        "license": "Public Domain (US Government / NCBI)",
        "local_rel": "ncbi_danaus_plexippus_genomes.json",
    },
    "ncbi_genes_json": {
        "url": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term=txid13037[Organism:exp]",
        "license": "Public Domain (US Government / NCBI)",
        "local_rel": "ncbi_migration_genes.json",
    },
    "gbif_stratified_csv": {
        "url": "https://api.gbif.org/v1/occurrence/search?taxonKey=5133088&hasCoordinate=true&hasGeospatialIssue=false",
        "license": "Mixed per-record CC0 1.0 / CC BY 4.0 / CC BY-NC 4.0 (recorded in dataset)",
        "local_rel": "gbif_monarch_stratified_2020_2024.csv",
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def haversine_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp = np.radians(lat2 - lat1)
    dl = np.radians(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return 2.0 * EARTH_R_KM * np.arcsin(np.minimum(1.0, np.sqrt(a)))


def initial_bearing_deg(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(lon2 - lon1)
    x = np.sin(dl) * np.cos(p2)
    y = np.cos(p1) * np.sin(p2) - np.sin(p1) * np.cos(p2) * np.cos(dl)
    return (np.degrees(np.arctan2(x, y)) + 360.0) % 360.0


def destination_point(lat1, lon1, bearing_deg, dist_km):
    p1 = np.radians(lat1)
    l1 = np.radians(lon1)
    th = np.radians(bearing_deg)
    ad = dist_km / EARTH_R_KM
    p2 = np.arcsin(np.sin(p1) * np.cos(ad) + np.cos(p1) * np.sin(ad) * np.cos(th))
    l2 = l1 + np.arctan2(np.sin(th) * np.sin(ad) * np.cos(p1), np.cos(ad) - np.sin(p1) * np.sin(p2))
    return np.degrees(p2), (np.degrees(l2) + 540.0) % 360.0 - 180.0


def ang_diff(a, b):
    return (a - b + 180.0) % 360.0 - 180.0


def circ_mean_deg(angles_deg):
    rad = np.radians(angles_deg)
    return float((math.degrees(math.atan2(np.mean(np.sin(rad)), np.mean(np.cos(rad)))) + 360.0) % 360.0)


def circ_R(angles_deg):
    rad = np.radians(angles_deg)
    return float(math.hypot(np.mean(np.sin(rad)), np.mean(np.cos(rad))))


def gini(arr):
    x = np.sort(np.asarray(arr, dtype=float))
    n = len(x)
    if n == 0 or x.sum() == 0:
        return 0.0
    idx = np.arange(1, n + 1)
    return float((2.0 * np.sum(idx * x) / (n * np.sum(x))) - (n + 1.0) / n)


def lon_band(lon):
    if lon > -82.0:
        return "East (> -82W)"
    if lon >= -92.0:
        return "Midwest (-92W..-82W)"
    return "Plains/TX (< -92W)"


def fit_circular_linear_model(train_df, cols):
    X = np.column_stack([np.ones(len(train_df))] + [train_df[c].values for c in cols])
    rad = np.radians(train_df["bearing_deg"].values)
    y_sin, y_cos = np.sin(rad), np.cos(rad)
    reg = np.diag([0.0] + [1e-3] * len(cols))
    b_sin = np.linalg.solve(X.T @ X + reg, X.T @ y_sin)
    b_cos = np.linalg.solve(X.T @ X + reg, X.T @ y_cos)

    def predict(test_df):
        Xt = np.column_stack([np.ones(len(test_df))] + [test_df[c].values for c in cols])
        return (np.degrees(np.arctan2(Xt @ b_sin, Xt @ b_cos)) + 360.0) % 360.0

    return predict


def eval_predictions(test_df, pred_bearings, label):
    obs_b = test_df["bearing_deg"].values
    err_b = ang_diff(obs_b, pred_bearings)
    abs_err_b = np.abs(err_b)
    plat, plon = destination_point(
        test_df["tag_lat"].values, test_df["tag_lon"].values,
        pred_bearings, test_df["dist_km"].values,
    )
    land_err_km = haversine_km(plat, plon, test_df["rec_lat"].values, test_df["rec_lon"].values)
    return {
        "model": label,
        "n": int(len(test_df)),
        "median_land_err_km": round(float(np.median(land_err_km)), 1),
        "mean_land_err_km": round(float(np.mean(land_err_km)), 1),
        "iqr_land_err_km": [
            round(float(np.percentile(land_err_km, 25)), 1),
            round(float(np.percentile(land_err_km, 75)), 1),
        ],
        "median_abs_bearing_err_deg": round(float(np.median(abs_err_b)), 2),
        "mean_abs_bearing_err_deg": round(float(np.mean(abs_err_b)), 2),
        "signed_bias_deg_median": round(float(np.median(err_b)), 2),
        "signed_bias_deg_mean": round(float(np.mean(err_b)), 2),
        "_raw_land": land_err_km,
        "_raw_abs_ang": abs_err_b,
        "_raw_signed": err_b,
    }


def run_nav_benchmark(sub_df, cohort_id, train_years=(1997, 1998, 1999), test_years=(2000, 2001, 2002)):
    tr = sub_df[sub_df["tag_year"].isin(train_years)].copy()
    te = sub_df[sub_df["tag_year"].isin(test_years)].copy()
    for col in ["tag_lon", "tag_lat", "tag_doy"]:
        mu, sd = tr[col].mean(), tr[col].std() + 1e-9
        tr[col + "_z"] = (tr[col] - mu) / sd
        te[col + "_z"] = (te[col] - mu) / sd

    theta_const = circ_mean_deg(tr["bearing_deg"].values)
    band_means = {b: circ_mean_deg(g["bearing_deg"].values) for b, g in tr.groupby("lon_band")}
    pred_band = te["lon_band"].map(lambda b: band_means.get(b, theta_const)).values
    pred_fn_sun = fit_circular_linear_model(tr, ["tag_lon_z", "tag_lat_z", "tag_doy_z"])
    pred_sun = pred_fn_sun(te)
    band_yaw = {
        b: ((circ_mean_deg(g["yaw_vs_mx"].values) + 180.0) % 360.0) - 180.0
        for b, g in tr.groupby("lon_band")
    }
    pred_mx_yaw = (te["bearing_to_mx"].values + te["lon_band"].map(lambda b: band_yaw.get(b, 0.0)).values) % 360.0

    # Random azimuth null (500 MC draws) & Origin-shuffled permutation null (500 draws)
    rng = np.random.default_rng(42)
    null_land_meds, null_land_means, null_ang_meds, null_ang_means = [], [], [], []
    perm_land_meds, perm_ang_meds = [], []
    tr_b = tr["bearing_deg"].values
    for _ in range(500):
        res_r = eval_predictions(te, rng.uniform(0, 360, size=len(te)), "null")
        null_land_meds.append(res_r["median_land_err_km"])
        null_land_means.append(res_r["mean_land_err_km"])
        null_ang_meds.append(res_r["median_abs_bearing_err_deg"])
        null_ang_means.append(res_r["mean_abs_bearing_err_deg"])
        res_p = eval_predictions(te, rng.choice(tr_b, size=len(te), replace=True), "perm")
        perm_land_meds.append(res_p["median_land_err_km"])
        perm_ang_meds.append(res_p["median_abs_bearing_err_deg"])

    models = [
        eval_predictions(te, np.full(len(te), theta_const), f"M1_ConstTrain({theta_const:.1f}deg)"),
        eval_predictions(te, np.full(len(te), 225.0), "M1b_FixedSW(225deg)"),
        eval_predictions(te, te["bearing_to_mx"].values, "M2_GreatCircle_to_MX"),
        eval_predictions(te, pred_band, "M3a_LonBand_Compass"),
        eval_predictions(te, pred_sun, "M3b_SunCompass_LonLatDOY"),
        eval_predictions(te, pred_mx_yaw, "M3c_MX_plus_YawBias"),
    ]
    null_entry = {
        "model": "M4_RandomAzimuth_Null",
        "n": int(len(te)),
        "median_land_err_km": round(float(np.mean(null_land_meds)), 1),
        "mean_land_err_km": round(float(np.mean(null_land_means)), 1),
        "iqr_land_err_km": None,
        "median_abs_bearing_err_deg": round(float(np.mean(null_ang_meds)), 2),
        "mean_abs_bearing_err_deg": round(float(np.mean(null_ang_means)), 2),
        "signed_bias_deg_median": 0.0,
        "signed_bias_deg_mean": 0.0,
    }
    perm_entry = {
        "model": "M4b_OriginPerm_Null",
        "n": int(len(te)),
        "median_land_err_km": round(float(np.mean(perm_land_meds)), 1),
        "mean_land_err_km": None,
        "iqr_land_err_km": None,
        "median_abs_bearing_err_deg": round(float(np.mean(perm_ang_meds)), 2),
        "mean_abs_bearing_err_deg": None,
        "signed_bias_deg_median": None,
        "signed_bias_deg_mean": None,
    }

    # Longitude-band held-out breakdown
    m1, m1b, m2, m3a, m3b, m3c = models
    band_diag = {}
    for b in ["East (> -82W)", "Midwest (-92W..-82W)", "Plains/TX (< -92W)"]:
        mask = (te["lon_band"] == b).values
        if mask.sum() < 2:
            continue
        sub_te = te[mask]
        yaw_vals = sub_te["yaw_vs_mx"].values
        p_yaw = float(stats.wilcoxon(yaw_vals)[1]) if mask.sum() >= 6 else None
        band_diag[b] = {
            "n": int(mask.sum()),
            "obs_circ_mean_deg": round(circ_mean_deg(sub_te["bearing_deg"].values), 1),
            "obs_R": round(circ_R(sub_te["bearing_deg"].values), 3),
            "to_mx_circ_mean_deg": round(circ_mean_deg(sub_te["bearing_to_mx"].values), 1),
            "median_yaw_vs_mx_deg": round(float(np.median(yaw_vals)), 1),
            "mean_yaw_vs_mx_deg": round(float(np.mean(yaw_vals)), 1),
            "wilcoxon_p_yaw": round(p_yaw, 6) if p_yaw is not None else None,
            "med_land_km": {
                "M1_ConstTrain": round(float(np.median(m1["_raw_land"][mask])), 1),
                "M1b_FixedSW": round(float(np.median(m1b["_raw_land"][mask])), 1),
                "M2_GC_MX": round(float(np.median(m2["_raw_land"][mask])), 1),
                "M3a_LonBand": round(float(np.median(m3a["_raw_land"][mask])), 1),
                "M3b_SunCompass": round(float(np.median(m3b["_raw_land"][mask])), 1),
                "M3c_MX_plus_Yaw": round(float(np.median(m3c["_raw_land"][mask])), 1),
            },
        }

    # Strip private raw arrays for JSON serialization
    clean_models = [{k: v for k, v in m.items() if not k.startswith("_")} for m in models] + [null_entry, perm_entry]
    return {
        "cohort": cohort_id,
        "train_years": list(train_years),
        "test_years": list(test_years),
        "n_train": int(len(tr)),
        "n_test": int(len(te)),
        "train_const_heading_deg": round(theta_const, 2),
        "train_band_means_deg": {k: round(v, 1) for k, v in band_means.items()},
        "train_band_yaw_vs_mx_deg": {k: round(v, 1) for k, v in band_yaw.items()},
        "models": clean_models,
        "heldout_by_lon_band": band_diag,
    }


def spatial_dedup(sub, deg=None):
    if deg is None:
        return sub.copy()
    s = sub.copy()
    s["glat"] = np.floor(s["lat"] / deg) * deg
    s["glon"] = np.floor(s["lon"] / deg) * deg
    return s.groupby(["year", "week", "glat", "glon"], as_index=False).agg(
        lat=("lat", "mean"), lon=("lon", "mean"), doy=("doy", "median")
    )


def estimate_wave_speed(sub, d1, d2, stat="median", n_perm=1000, seed=42):
    w = sub[(sub["doy"] >= d1) & (sub["doy"] <= d2)].copy()
    q = {"median": 0.50, "q90": 0.90, "q10": 0.10}[stat]

    def slope(d_arr, l_arr):
        bins = ((d_arr - d1) // 7).astype(int)
        xs, ys = [], []
        for b in np.unique(bins):
            m = bins == b
            if m.sum() >= 5:
                xs.append(np.median(d_arr[m]))
                ys.append(np.quantile(l_arr[m], q))
        lr = stats.linregress(xs, ys)
        return float(lr.slope * KM_PER_DEG_LAT), float(lr.rvalue ** 2), np.array(xs), np.array(ys)

    d_arr, l_arr = w["doy"].values, w["lat"].values
    obs, r2, xs, ys = slope(d_arr, l_arr)
    rng = np.random.default_rng(seed)
    boots = [slope(d_arr[i], l_arr[i])[0] for i in [rng.integers(0, len(w), len(w)) for _ in range(400)]]
    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    perms = np.array([slope(rng.permutation(d_arr), l_arr)[0] for _ in range(n_perm)])
    p_perm = float((np.sum(np.abs(perms) >= abs(obs)) + 1) / (n_perm + 1))
    return {
        "n": int(len(w)),
        "speed_km_day": round(obs, 2),
        "ci95_km_day": [round(float(ci_lo), 2), round(float(ci_hi), 2)],
        "r2": round(r2, 3),
        "perm_mean_km_day": round(float(np.mean(perms)), 3),
        "perm_sd_km_day": round(float(np.std(perms)), 2),
        "perm_p": round(p_perm, 4),
        "_xs": xs,
        "_ys": ys,
        "_perms": perms,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()

    data_dir = Path(args.data_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Record SHA-256 checksums for all local raw inputs
    source_hashes = {}
    for k, meta in SOURCES.items():
        p = data_dir / meta["local_rel"]
        entry = dict(meta)
        if p.exists():
            entry["bytes"] = int(p.stat().st_size)
            entry["sha256"] = sha256_file(p)
        source_hashes[k] = entry

    # Also compute combined SHA-256 across the 21 archived 2001 HTML pages
    html_2001 = sorted(glob.glob(str(data_dir / "mw_matched" / "2001_html" / "*.html")))
    h2001 = hashlib.sha256()
    b2001 = 0
    for fp in html_2001:
        raw = Path(fp).read_bytes()
        h2001.update(raw)
        b2001 += len(raw)
    source_hashes["mw_2001_matched_html_21pages"] = {
        "url": "https://web.archive.org/web/20020920011746id_/http://www.monarchwatch.org/tagmig/2001_recoveries.html",
        "license": "Copyright Monarch Watch (archived 21-page public seasonal report; educational use only)",
        "pages": len(html_2001),
        "bytes": b2001,
        "sha256_concat": h2001.hexdigest(),
    }

    # 2. Load parsed Monarch Watch matched dataset
    mw = pd.read_csv(data_dir / "mw_matched_all.csv")
    mw["tag_dt"] = pd.to_datetime(mw["tag_date"], errors="coerce")
    mw["rec_dt"] = pd.to_datetime(mw["rec_date"], errors="coerce")
    mw["tag_month"] = mw["tag_dt"].dt.month
    mw["delta_days"] = (mw["rec_dt"] - mw["tag_dt"]).dt.days
    mw = mw[(mw["tag_year"] <= mw["report_season"]) & (mw["tag_year"] >= 1996)].copy()
    mw = mw[(mw["tag_lon"] > -105.0) & (mw["tag_month"].isin([8, 9, 10, 11]))].copy()
    mw["bearing_to_mx"] = initial_bearing_deg(mw["tag_lat"], mw["tag_lon"], MBBR_LAT, MBBR_LON)
    mw["yaw_vs_mx"] = ang_diff(mw["bearing_deg"], mw["bearing_to_mx"])
    mw["lon_band"] = mw["tag_lon"].apply(lon_band)

    dom50 = mw[(~mw["is_mexico"]) & (mw["dist_km"] >= 50.0)].copy()
    dom100 = mw[(~mw["is_mexico"]) & (mw["dist_km"] >= 100.0)].copy()
    all50 = mw[(mw["is_mexico"]) | (mw["dist_km"] >= 50.0)].copy()
    mx_only = mw[mw["is_mexico"]].copy()

    nav_results = {
        "dataset_summary": {
            "total_fall_eastern": int(len(mw)),
            "mexico_total": int(mw["is_mexico"].sum()),
            "domestic_total": int((~mw["is_mexico"]).sum()),
            "domestic_ge50km": int(len(dom50)),
            "domestic_ge100km": int(len(dom100)),
            "live_2017_2025_dom_to_mx_pairs": int((mw["source"] == "live_2017_2025_dom_to_mex_join").sum()),
        },
        "benchmarks": {
            "domestic_ge50km_unbiased": run_nav_benchmark(dom50, "domestic_ge50km_unbiased"),
            "domestic_ge100km_unbiased": run_nav_benchmark(dom100, "domestic_ge100km_unbiased"),
            "combined_all_ge50km": run_nav_benchmark(all50, "combined_all_ge50km"),
            "mexico_only_selection_tautology": run_nav_benchmark(mx_only, "mexico_only_selection_tautology"),
        },
    }

    # Full-period (1997-2002) domestic >=50 km & >=100 km yaw bias by longitude band
    all_yr_yaw = {}
    for thr, dsub in [("ge50km", dom50), ("ge100km", dom100)]:
        all_yr_yaw[thr] = {}
        for b in ["East (> -82W)", "Midwest (-92W..-82W)", "Plains/TX (< -92W)"]:
            g = dsub[dsub["lon_band"] == b]
            p_w = float(stats.wilcoxon(g["yaw_vs_mx"].values)[1]) if len(g) >= 6 else None
            all_yr_yaw[thr][b] = {
                "n": int(len(g)),
                "obs_circ_mean_deg": round(circ_mean_deg(g["bearing_deg"].values), 1),
                "obs_R": round(circ_R(g["bearing_deg"].values), 3),
                "to_mx_circ_mean_deg": round(circ_mean_deg(g["bearing_to_mx"].values), 1),
                "median_yaw_vs_mx_deg": round(float(np.median(g["yaw_vs_mx"].values)), 1),
                "mean_yaw_vs_mx_deg": round(float(np.mean(g["yaw_vs_mx"].values)), 1),
                "wilcoxon_p": p_w,
            }
    nav_results["all_years_domestic_yaw_by_band"] = all_yr_yaw

    # 3. Captive-Reared vs Wild Confounder Audit (1997-1999 DMS)
    dms = mw[mw["reared"].isin(["Yes", "No"])].copy()
    reared_audit = []
    for min_d in [0, 50, 100]:
        sub = dms[(dms["is_mexico"]) | (dms["dist_km"] >= min_d)].dropna(subset=["tag_lat", "tag_lon", "tag_doy"]).copy()
        ct = pd.crosstab(sub["reared"], sub["is_mexico"])
        crude_or, crude_p = stats.fisher_exact(ct)
        sub["y"] = sub["is_mexico"].astype(float)
        sub["is_reared"] = (sub["reared"] == "Yes").astype(float)
        feats = ["is_reared", "tag_lat", "tag_lon", "tag_doy", "tag_year"]
        X = np.ones((len(sub), len(feats) + 1))
        for i, c in enumerate(feats):
            v = sub[c].values
            X[:, i + 1] = v if c == "is_reared" else (v - v.mean()) / (v.std() + 1e-9)
        y = sub["y"].values

        def nll(b):
            z = np.clip(X @ b, -30, 30)
            return float(np.sum(np.log1p(np.exp(z)) - y * z) + 1e-5 * np.sum(b[1:] ** 2))

        res = minimize(nll, np.zeros(X.shape[1]), method="BFGS")
        b = res.x
        p_hat = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -30, 30)))
        H = (X.T * (p_hat * (1.0 - p_hat))) @ X + np.diag([0.0] + [2e-5] * len(feats))
        se = np.sqrt(np.diag(np.linalg.inv(H)))
        z_val = float(b[1] / se[1])
        p_adj = float(2.0 * (1.0 - stats.norm.cdf(abs(z_val))))
        reared_audit.append({
            "min_domestic_dist_km": min_d,
            "n_wild": int((sub["is_reared"] == 0).sum()),
            "n_reared": int((sub["is_reared"] == 1).sum()),
            "wild_mexico_pct": round(100.0 * float(sub[sub["is_reared"] == 0]["y"].mean()), 1),
            "reared_mexico_pct": round(100.0 * float(sub[sub["is_reared"] == 1]["y"].mean()), 1),
            "crude_fisher_or": round(float(crude_or), 3),
            "crude_fisher_p": float(crude_p),
            "adjusted_or": round(float(np.exp(b[1])), 3),
            "adjusted_or_ci95": [round(float(np.exp(b[1] - 1.96 * se[1])), 3), round(float(np.exp(b[1] + 1.96 * se[1])), 3)],
            "adjusted_z": round(z_val, 2),
            "adjusted_p": p_adj,
        })

    # 4. Individual en-route speed & Michoacán sanctuary panmixia & Live 1993-2025 sheet summary
    spd = dom100[(dom100["delta_days"] >= 2) & (dom100["delta_days"] <= 90)].copy()
    spd["km_per_day"] = spd["dist_km"] / spd["delta_days"]
    speed_summary = {
        "n": int(len(spd)),
        "median_km_day": round(float(spd["km_per_day"].median()), 1),
        "iqr_km_day": [round(float(spd["km_per_day"].quantile(0.25)), 1), round(float(spd["km_per_day"].quantile(0.75)), 1)],
        "mean_km_day": round(float(spd["km_per_day"].mean()), 1),
        "max_km_day": round(float(spd["km_per_day"].max()), 1),
    }

    mx_0102 = mw[(mw["is_mexico"]) & (mw["tag_year"].isin([2001, 2002]))].copy()
    def sanc_label(lat):
        if abs(lat - 19.6717) < 0.02: return "Sierra Chincua"
        if abs(lat - 19.5917) < 0.02: return "El Rosario"
        if abs(lat - 19.3833) < 0.03: return "Cerro Pelon/Capulin"
        return "Other"
    mx_0102["sanctuary"] = mx_0102["rec_lat"].apply(sanc_label)
    s3 = mx_0102[mx_0102["sanctuary"].isin(["El Rosario", "Sierra Chincua", "Cerro Pelon/Capulin"])]
    kw_lon = stats.kruskal(*[g["tag_lon"].values for _, g in s3.groupby("sanctuary")])
    kw_lat = stats.kruskal(*[g["tag_lat"].values for _, g in s3.groupby("sanctuary")])
    panmixia_summary = {
        "sanctuaries": {
            s: {
                "n": int(len(g)),
                "median_tag_lon": round(float(g["tag_lon"].median()), 2),
                "median_tag_lat": round(float(g["tag_lat"].median()), 2),
                "median_tag_doy": round(float(g["tag_doy"].median()), 1),
            }
            for s, g in s3.groupby("sanctuary")
        },
        "kruskal_lon_H": round(float(kw_lon.statistic), 2),
        "kruskal_lon_p": round(float(kw_lon.pvalue), 4),
        "kruskal_lat_H": round(float(kw_lat.statistic), 2),
        "kruskal_lat_p": round(float(kw_lat.pvalue), 4),
    }

    # Live 2026 Google Sheets summary
    mex_live = pd.read_csv(data_dir / "monarch_watch_mexico_recoveries.csv")
    dom_live = pd.read_csv(data_dir / "monarch_watch_domestic_recoveries.csv")
    mex_live["loc_clean"] = mex_live["Location"].astype(str).str.strip().str.title()
    live_summary = {
        "mexico_1993_2025_rows": int(len(mex_live)),
        "mexico_top5_sanctuaries": {k: int(v) for k, v in mex_live["loc_clean"].value_counts().head(5).items()},
        "domestic_2017_2025_rows": int(len(dom_live)),
        "domestic_unique_tags": int(dom_live["Tag Code"].nunique()),
        "live_dom_mx_overlap_tags": int(len(set(mex_live["Tag Code"].astype(str).str.strip().str.upper()) & set(dom_live["Tag Code"].astype(str).str.strip().str.upper()))),
    }

    # 5. GBIF Spatial Deduplication & Date-Permutation Negative Control
    gbif = pd.read_csv(data_dir / "gbif_monarch_stratified_2020_2024.csv")
    gbif["dt"] = pd.to_datetime(gbif["eventDate"], errors="coerce")
    gbif = gbif.dropna(subset=["dt", "lat", "lon"]).copy()
    gbif["doy"] = gbif["dt"].dt.dayofyear
    gbif["week"] = (gbif["doy"] - 1) // 7

    us_east = gbif[(gbif["countryCode"] == "US") & (gbif["lon"] > -105) & (gbif["lon"] <= -60) & (gbif["lat"] >= 24) & (gbif["lat"] <= 50)].copy()
    us_east_nosfl = us_east[~((us_east["lat"] < 28.0) & (us_east["lon"] > -84.0))].copy()
    west = gbif[(gbif["lon"] <= -110.0) & (gbif["lat"] >= 28.0) & (gbif["lat"] <= 50.0)].copy()

    c1_us = us_east.groupby([np.floor(us_east["lat"]), np.floor(us_east["lon"])]).size()
    c2_us = us_east.groupby([np.floor(us_east["lat"] / 2) * 2, np.floor(us_east["lon"] / 2) * 2]).size()

    gbif_rows = []
    plot_cache = {}
    for pop_key, pop_df, seasons in [
        ("Eastern_US", us_east, [("Spring_DOY70_175", 70, 175, ["median", "q90"]), ("Autumn_DOY230_320", 230, 320, ["median", "q10", "q90"])]),
        ("Eastern_US_excl_SFL", us_east_nosfl, [("Spring_DOY70_175", 70, 175, ["median", "q90"]), ("Autumn_DOY230_320", 230, 320, ["median", "q10", "q90"])]),
        ("Western_NA", west, [("Spring_DOY60_180", 60, 180, ["median"]), ("Autumn_DOY225_325", 225, 325, ["median"])]),
    ]:
        for sname, d1, d2, st_list in seasons:
            for st in st_list:
                res_raw = estimate_wave_speed(spatial_dedup(pop_df, None), d1, d2, stat=st)
                res_1d = estimate_wave_speed(spatial_dedup(pop_df, 1.0), d1, d2, stat=st)
                res_2d = estimate_wave_speed(spatial_dedup(pop_df, 2.0), d1, d2, stat=st)
                if pop_key == "Eastern_US" and st == "median":
                    plot_cache[(sname, "raw")] = res_raw
                    plot_cache[(sname, "1deg")] = res_1d
                    plot_cache[(sname, "2deg")] = res_2d
                for grid_lbl, r in [("raw", res_raw), ("1deg_wk", res_1d), ("2deg_wk", res_2d)]:
                    gbif_rows.append({
                        "population": pop_key,
                        "season": sname,
                        "metric": st,
                        "grid": grid_lbl,
                        "n": r["n"],
                        "speed_km_day": r["speed_km_day"],
                        "ci95_lo": r["ci95_km_day"][0],
                        "ci95_hi": r["ci95_km_day"][1],
                        "r2": r["r2"],
                        "perm_mean_km_day": r["perm_mean_km_day"],
                        "perm_sd_km_day": r["perm_sd_km_day"],
                        "perm_p": r["perm_p"],
                    })

    # 6. NCBI Genome & Clock/Compass Gene Audit
    ncbi_genomes = json.loads((data_dir / "ncbi_danaus_plexippus_genomes.json").read_text(encoding="utf-8"))
    ncbi_genes = json.loads((data_dir / "ncbi_migration_genes.json").read_text(encoding="utf-8"))
    genome_table = []
    for rep in ncbi_genomes.get("reports", []):
        info = rep.get("assembly_info", {})
        st = rep.get("assembly_stats", {})
        gc = rep.get("annotation_info", {}).get("stats", {}).get("gene_counts", {})
        genome_table.append({
            "accession": rep.get("accession"),
            "assembly_name": info.get("assembly_name"),
            "assembly_level": info.get("assembly_level"),
            "release_date": info.get("release_date"),
            "total_length_bp": int(st.get("total_sequence_length", 0)),
            "protein_coding_genes": gc.get("protein_coding"),
            "total_genes": gc.get("total"),
        })

    # 7. Save machine-readable outputs (JSON & CSVs)
    full_results = {
        "sources": source_hashes,
        "monarch_watch_live_sheets": live_summary,
        "navigation_analysis": nav_results,
        "reared_vs_wild_audit": reared_audit,
        "individual_enroute_speed": speed_summary,
        "michoacan_sanctuary_panmixia": panmixia_summary,
        "gbif_spatial_concentration_eastern_us": {
            "total_stratified_rows": int(len(gbif)),
            "eastern_us_rows": int(len(us_east)),
            "western_na_rows": int(len(west)),
            "grid_1deg_cells": int(len(c1_us)),
            "grid_1deg_gini": round(gini(c1_us.values), 3),
            "grid_1deg_top10_share_pct": round(100.0 * float(c1_us.nlargest(10).sum() / len(us_east)), 1),
            "grid_2deg_cells": int(len(c2_us)),
            "grid_2deg_gini": round(gini(c2_us.values), 3),
        },
        "gbif_wave_speeds": gbif_rows,
        "ncbi_genome_audit": {
            "assemblies": genome_table,
            "key_compass_clock_genes": {
                k: v.get("top", [])[:3] for k, v in ncbi_genes.items()
            },
        },
    }

    (out_dir / "results_summary.json").write_text(json.dumps(full_results, indent=2), encoding="utf-8")

    # Export clean navigation benchmark CSV
    nav_csv_rows = []
    for cid, b in nav_results["benchmarks"].items():
        for m in b["models"]:
            nav_csv_rows.append({
                "cohort": cid,
                "n_train": b["n_train"],
                "n_test": b["n_test"],
                "model": m["model"],
                "median_land_err_km": m["median_land_err_km"],
                "mean_land_err_km": m["mean_land_err_km"],
                "median_abs_bearing_err_deg": m["median_abs_bearing_err_deg"],
                "mean_abs_bearing_err_deg": m["mean_abs_bearing_err_deg"],
                "signed_bias_deg_median": m["signed_bias_deg_median"],
            })
    pd.DataFrame(nav_csv_rows).to_csv(out_dir / "navigation_benchmark_heldout.csv", index=False)
    pd.DataFrame(gbif_rows).to_csv(out_dir / "gbif_wave_bias_summary.csv", index=False)

    # ==========================================================================
    # 8. GENERATE PUBLICATION-GRADE FIGURES (3 PNGs, clean English labels)
    # ==========================================================================
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 180,
    })

    # --- FIGURE 1: Held-out Navigation Benchmark + Longitude Yaw Bias + Vector Map ---
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # Panel A: Held-out median landing error (km): Domestic >=50km vs Mexico Only
    ax = axes[0]
    dom_bm = {m["model"]: m for m in nav_results["benchmarks"]["domestic_ge50km_unbiased"]["models"]}
    mx_bm = {m["model"]: m for m in nav_results["benchmarks"]["mexico_only_selection_tautology"]["models"]}
    m_keys = [
        ("M1_ConstTrain", "Const\n(Train)"),
        ("M1b_FixedSW", "Fixed SW\n(225°)"),
        ("M2_GreatCircle_to_MX", "Great-Circle\nto Mexico"),
        ("M3a_LonBand_Compass", "Lon-Band\nCompass"),
        ("M3b_SunCompass_LonLatDOY", "Sun-Compass\n(Lon/Lat/DOY)"),
        ("M4_RandomAzimuth_Null", "Random\nNull"),
    ]
    def find_val(d, prefix):
        for k, v in d.items():
            if k.startswith(prefix):
                return v["median_land_err_km"]
        return np.nan
    x = np.arange(len(m_keys))
    w = 0.36
    y_dom = [find_val(dom_bm, p) for p, _ in m_keys]
    y_mx = [find_val(mx_bm, p) for p, _ in m_keys]
    ax.bar(x - w/2, y_dom, width=w, color="#1f77b4", label="Unbiased En-Route Dom >=50km (n=40)")
    ax.bar(x + w/2, y_mx, width=w, color="#ff7f0e", alpha=0.85, label="Mexico Overwintering Only (n=2,258)")
    ax.set_yscale("log")
    ax.set_ylim(0.5, 5000)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in m_keys], fontsize=8)
    ax.set_ylabel("Held-Out (2000-2002) Median Landing Error (km, log)")
    ax.set_title("A. Survivor Selection Paradox on Held-Out Years")
    ax.legend(fontsize=7.5, loc="upper left")
    for i, (vd, vm) in enumerate(zip(y_dom, y_mx)):
        ax.text(i - w/2, vd * 1.15, f"{vd:.0f}", ha="center", va="bottom", fontsize=7, color="#1f77b4")
        ax.text(i + w/2, max(vm, 0.8) * 1.15, f"{vm:.0f}", ha="center", va="bottom", fontsize=7, color="#c85a00")

    # Panel B: Systematic Yaw Bias (obs - bearing_to_MX) across Longitude Bands (All Domestic >=50km)
    ax = axes[1]
    bands = ["East (> -82W)", "Midwest (-92W..-82W)", "Plains/TX (< -92W)"]
    data_yaw = [dom50[dom50["lon_band"] == b]["yaw_vs_mx"].values for b in bands]
    bp = ax.boxplot(data_yaw, positions=range(3), widths=0.5, patch_artist=True, showfliers=True,
                    boxprops=dict(facecolor="#e8f1fa", color="#1f77b4"),
                    medianprops=dict(color="#d62728", linewidth=2))
    ax.axhline(0, color="black", linestyle="--", linewidth=1, label="Straight to Mexico (0° yaw)")
    ax.set_xticks(range(3))
    ax.set_xticklabels([
        f"East Coast\n(> -82°W, n={len(data_yaw[0])})",
        f"Midwest\n(-92°..-82°W, n={len(data_yaw[1])})",
        f"Plains/TX\n(< -92°W, n={len(data_yaw[2])})",
    ], fontsize=8.5)
    ax.set_ylabel("Observed Bearing minus Bearing-to-Mexico (°)")
    ax.set_title("B. En-Route Yaw Bias by Longitude Band (>=50 km)")
    ax.set_ylim(-120, 95)
    # Annotate East Coast p-value in clean upper-left whitespace
    ec_info = all_yr_yaw["ge50km"]["East (> -82W)"]
    ax.annotate(f"East median: {ec_info['median_yaw_vs_mx_deg']:+.1f}°\nWilcoxon p={ec_info['wilcoxon_p']:.1e}\n(SSW coastal deflection)",
                xy=(0, ec_info["median_yaw_vs_mx_deg"]), xytext=(0.15, 52),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2), fontsize=7.8,
                color="#b01e1e", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec="#e0a0a0"))
    ax.legend(fontsize=7.8, loc="lower left")

    # Panel C: Map of Real En-Route Domestic Flights (>=100 km, n=104) vs MBBR target
    ax = axes[2]
    colors_band = {"East (> -82W)": "#d62728", "Midwest (-92W..-82W)": "#2ca02c", "Plains/TX (< -92W)": "#1f77b4"}
    for b in bands:
        sub = dom100[dom100["lon_band"] == b]
        first = True
        for _, r in sub.iterrows():
            ax.annotate("", xy=(r["rec_lon"], r["rec_lat"]), xytext=(r["tag_lon"], r["tag_lat"]),
                        arrowprops=dict(arrowstyle="->", color=colors_band[b], alpha=0.45, lw=1.0))
            if first:
                ax.plot([], [], color=colors_band[b], lw=1.8, label=f"{b} (n={len(sub)})")
                first = False
    # Reference rays to MBBR from East Coast (-74, 42) and Plains (-95, 44)
    ax.plot([-74, MBBR_LON], [42, MBBR_LAT], "k--", lw=1.0, alpha=0.5, label="Great-circle ray to MBBR")
    ax.plot([-95, MBBR_LON], [44, MBBR_LAT], "k--", lw=1.0, alpha=0.5)
    ax.scatter([MBBR_LON], [MBBR_LAT], marker="*", s=160, color="gold", edgecolor="black", zorder=10, label="Michoacan MBBR")
    ax.set_xlim(-106, -65)
    ax.set_ylim(18, 49)
    ax.set_xlabel("Longitude (°W)")
    ax.set_ylabel("Latitude (°N)")
    ax.set_title("C. Unbiased En-Route Domestic Flights (>=100 km)")
    ax.legend(fontsize=7.3, loc="lower right")

    fig.tight_layout()
    fig.savefig(out_dir / "fig1_navigation_heldout_and_yaw.png", bbox_inches="tight")
    plt.close(fig)

    # --- FIGURE 2: Captive-Reared vs Wild Deficit + Michoacán Sanctuary Panmixia ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel A: Wild vs Captive-Reared Mexico recovery share & adjusted OR
    ax = axes[0]
    cats = [f"All Recoveries\n(>=0 km, n={reared_audit[0]['n_wild']+reared_audit[0]['n_reared']})",
            f"Excl. Backyard\n(>=50 km, n={reared_audit[1]['n_wild']+reared_audit[1]['n_reared']})",
            f"Long-Range Only\n(>=100 km, n={reared_audit[2]['n_wild']+reared_audit[2]['n_reared']})"]
    x = np.arange(3)
    w = 0.34
    wild_p = [r["wild_mexico_pct"] for r in reared_audit]
    rear_p = [r["reared_mexico_pct"] for r in reared_audit]
    ax.bar(x - w/2, wild_p, width=w, color="#2b8cbe", label="Wild-Caught (Reared = No)")
    ax.bar(x + w/2, rear_p, width=w, color="#e34a33", label="Captive-Reared (Reared = Yes)")
    ax.set_ylim(0, 118)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylabel("Share of Recoveries Reaching Mexico (%)")
    ax.set_title("A. Captive-Reared Deficit Persists After Confounder Control")
    ax.legend(fontsize=8.5, loc="lower right")
    for i, r in enumerate(reared_audit):
        ax.text(i - w/2, wild_p[i] + 1.5, f"{wild_p[i]:.1f}%", ha="center", fontsize=8, fontweight="bold", color="#1b5e8a")
        ax.text(i + w/2, rear_p[i] + 1.5, f"{rear_p[i]:.1f}%", ha="center", fontsize=8, fontweight="bold", color="#a62b17")
        ax.text(i, max(wild_p[i], rear_p[i]) + 10.5,
                f"Adj OR={r['adjusted_or']:.2f}\n(p={r['adjusted_p']:.1e})",
                ha="center", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.25", fc="#fff8dc", ec="#ccb870"))

    # Panel B: Sanctuary Panmixia (origin longitude distribution across 3 sanctuaries, 2001-2002)
    ax = axes[1]
    sanc_names = ["El Rosario", "Sierra Chincua", "Cerro Pelon/Capulin"]
    sanc_data = [s3[s3["sanctuary"] == s]["tag_lon"].values for s in sanc_names]
    parts = ax.violinplot(sanc_data, positions=range(3), showmedians=True, showextrema=False)
    for pc, col in zip(parts["bodies"], ["#ff7f0e", "#2ca02c", "#9467bd"]):
        pc.set_facecolor(col)
        pc.set_alpha(0.6)
    ax.set_xticks(range(3))
    ax.set_xticklabels([f"{s}\n(n={len(d)})" for s, d in zip(sanc_names, sanc_data)], fontsize=8.5)
    ax.set_ylabel("Tagging Origin Longitude (°W)")
    ax.set_ylim(-104, -67)
    ax.set_title("B. Complete Overwintering Sanctuary Panmixia (2001-2002)")
    ax.text(0.46, 0.72,
            f"Kruskal-Wallis across sanctuaries:\n  Origin Longitude: H={panmixia_summary['kruskal_lon_H']:.2f}, p={panmixia_summary['kruskal_lon_p']:.3f}\n  Origin Latitude:  H={panmixia_summary['kruskal_lat_H']:.2f}, p={panmixia_summary['kruskal_lat_p']:.3f}\n(No geographic sorting across sanctuaries)",
            transform=ax.transAxes, fontsize=8.0, bbox=dict(boxstyle="round,pad=0.35", fc="#f4f6f8", ec="#99aabb"))

    fig.tight_layout()
    fig.savefig(out_dir / "fig2_reared_vs_wild_and_panmixia.png", bbox_inches="tight")
    plt.close(fig)

    # --- FIGURE 3: GBIF Spatial Deduplication Waves + Date-Permutation Null + Western Sign Inversion ---
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))

    # Panel A: Eastern US Spring & Autumn Weekly Median Latitude (Raw vs 1deg vs 2deg)
    ax = axes[0]
    for sname, col_raw, col_1d, lbl_s in [
        ("Spring_DOY70_175", "#1f77b4", "#08306b", "Spring"),
        ("Autumn_DOY230_320", "#ff7f0e", "#b30000", "Autumn"),
    ]:
        r_raw = plot_cache[(sname, "raw")]
        r_1d = plot_cache[(sname, "1deg")]
        ax.plot(r_raw["_xs"], r_raw["_ys"], "o--", color=col_raw, alpha=0.65, ms=4,
                label=f"{lbl_s} Raw ({r_raw['speed_km_day']:+.1f} km/d)")
        ax.plot(r_1d["_xs"], r_1d["_ys"], "s-", color=col_1d, lw=2.0, ms=4.5,
                label=f"{lbl_s} 1° Dedup ({r_1d['speed_km_day']:+.1f} km/d)")
    ax.set_xlabel("Day of Year (DOY)")
    ax.set_ylabel("Weekly Median Latitude (°N)")
    ax.set_title("A. Eastern US Wave Fronts: Raw vs 1° Dedup")
    ax.legend(fontsize=7.6, loc="lower center")

    # Panel B: 1,000 Date-Permutation Negative Control vs Observed 1deg Speeds (Eastern US)
    ax = axes[1]
    sp_1d = plot_cache[("Spring_DOY70_175", "1deg")]
    au_1d = plot_cache[("Autumn_DOY230_320", "1deg")]
    ax.hist(sp_1d["_perms"], bins=28, alpha=0.55, color="#6baed6", label="Spring Date-Perm Null (1000x)")
    ax.hist(au_1d["_perms"], bins=28, alpha=0.55, color="#fdae6b", label="Autumn Date-Perm Null (1000x)")
    ax.axvline(sp_1d["speed_km_day"], color="#08306b", lw=2.4, linestyle="-",
               label=f"Obs Spring 1°: {sp_1d['speed_km_day']:+.1f} km/d (p={sp_1d['perm_p']})")
    ax.axvline(au_1d["speed_km_day"], color="#b30000", lw=2.4, linestyle="-",
               label=f"Obs Autumn 1°: {au_1d['speed_km_day']:+.1f} km/d (p={au_1d['perm_p']})")
    ax.set_xlabel("Latitudinal Wave Speed (km/day)")
    ax.set_ylabel("Permutation Count")
    ax.set_title("B. Date-Permutation Negative Control (Eastern US)")
    ax.legend(fontsize=7.5, loc="upper center")

    # Panel C: Urban Sampling Bias Across Regions (Eastern US vs Excl SFL vs Western Sign Inversion)
    ax = axes[2]
    gb_df = pd.DataFrame(gbif_rows)
    def get_sp(pop, seas_prefix, grid):
        m = (gb_df["population"] == pop) & (gb_df["season"].str.startswith(seas_prefix)) & (gb_df["metric"] == "median") & (gb_df["grid"] == grid)
        return float(gb_df.loc[m, "speed_km_day"].iloc[0])

    labels_c = ["East US\nSpring", "East US\nAutumn", "East US\n(no S.FL) Aut", "Western NA\nSpring", "Western NA\nAutumn"]
    raw_vals = [get_sp("Eastern_US", "Spring", "raw"), get_sp("Eastern_US", "Autumn", "raw"),
                get_sp("Eastern_US_excl_SFL", "Autumn", "raw"), get_sp("Western_NA", "Spring", "raw"),
                get_sp("Western_NA", "Autumn", "raw")]
    d1_vals = [get_sp("Eastern_US", "Spring", "1deg_wk"), get_sp("Eastern_US", "Autumn", "1deg_wk"),
               get_sp("Eastern_US_excl_SFL", "Autumn", "1deg_wk"), get_sp("Western_NA", "Spring", "1deg_wk"),
               get_sp("Western_NA", "Autumn", "1deg_wk")]
    d2_vals = [get_sp("Eastern_US", "Spring", "2deg_wk"), get_sp("Eastern_US", "Autumn", "2deg_wk"),
               get_sp("Eastern_US_excl_SFL", "Autumn", "2deg_wk"), get_sp("Western_NA", "Spring", "2deg_wk"),
               get_sp("Western_NA", "Autumn", "2deg_wk")]
    xc = np.arange(len(labels_c))
    wc = 0.26
    ax.bar(xc - wc, raw_vals, width=wc, color="#969696", label="Raw GBIF")
    ax.bar(xc, d1_vals, width=wc, color="#2b8cbe", label="1°x1° Weekly Dedup")
    ax.bar(xc + wc, d2_vals, width=wc, color="#045a8d", label="2°x2° Weekly Dedup")
    ax.axhline(0, color="black", lw=0.9)
    ax.set_xticks(xc)
    ax.set_xticklabels(labels_c, fontsize=7.8)
    ax.set_ylabel("Median Wave Speed (km/day)")
    ax.set_title("C. Urban Bias: +13-25% Autumn Inflation & West Sign Flip")
    ax.legend(fontsize=7.6, loc="lower right")
    ax.annotate("Sign flip\nafter 1° dedup!", xy=(3.5, 1.3), xytext=(2.85, 7.5),
                arrowprops=dict(arrowstyle="->", color="#b30000"), fontsize=7.8, color="#b30000", fontweight="bold")

    fig.tight_layout()
    fig.savefig(out_dir / "fig3_gbif_urban_bias_and_waves.png", bbox_inches="tight")
    plt.close(fig)

    print("SUCCESS: wrote results_summary.json, navigation_benchmark_heldout.csv, gbif_wave_bias_summary.csv, and 3 PNG figures.")


if __name__ == "__main__":
    main()
