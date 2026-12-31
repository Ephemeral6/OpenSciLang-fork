#!/usr/bin/env python3
"""
Reproducible empirical analysis for Monarch Butterfly multi-generation spring relay,
laboratory geomagnetic compass & coldness recalibration audit, Mexican overwintering
elevation microclimate bounds, and East-West flight-power denominator audit.

Usage:
    python reproduce_monarch_relay_compass_microclimate.py [--data-dir .local-data] [--out-dir .]

All network downloads use timeout=30s and total <= 79 MB from public open sources.
No copyrighted raw tables are redistributed; only aggregated outputs and figures are written.
"""

import argparse
import hashlib
import json
import os
import time
import urllib.parse
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

HDR = {"User-Agent": "OpenSciLang-Research/1.0"}
SEED = 20261231


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_download(url: str, path: str) -> tuple[int, str]:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if not os.path.exists(path):
        req = urllib.request.Request(url, headers=HDR)
        with urllib.request.urlopen(req, timeout=30) as r, open(path, "wb") as f:
            while True:
                chunk = r.read(1024 * 256)
                if not chunk:
                    break
                f.write(chunk)
    return os.path.getsize(path), sha256_file(path)


def fetch_nasa_power(lat: float, lon: float, start: str, end: str, params: str) -> dict:
    q = urllib.parse.urlencode(
        {
            "parameters": params,
            "community": "AG",
            "longitude": lon,
            "latitude": lat,
            "start": start,
            "end": end,
            "format": "JSON",
        }
    )
    url = "https://power.larc.nasa.gov/api/temporal/daily/point?" + q
    req = urllib.request.Request(url, headers=HDR)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def circ_stats(deg_arr) -> dict:
    a = np.deg2rad(np.asarray(deg_arr, dtype=float))
    n = len(a)
    C = float(np.mean(np.cos(a)))
    S = float(np.mean(np.sin(a)))
    R = float(np.hypot(C, S))
    mu = float(np.rad2deg(np.arctan2(S, C)) % 360.0)
    Z = float(n * R * R)
    p = float(np.exp(np.sqrt(1 + 4 * n + 4 * (n**2 - (n * R) ** 2)) - (1 + 2 * n)))
    csd = float(np.rad2deg(np.sqrt(max(0.0, -2.0 * np.log(max(R, 1e-12))))))
    return {"n": n, "mean_deg": mu, "R": R, "Z": Z, "rayleigh_p": p, "circ_sd_deg": csd}


def v_test(deg_arr, target_deg: float) -> dict:
    a = np.deg2rad(np.asarray(deg_arr, dtype=float))
    t = np.deg2rad(target_deg)
    n = len(a)
    V = float(np.mean(np.cos(a - t)))
    u = float(np.sqrt(2 * n) * V)
    p = float(1.0 - stats.norm.cdf(u))
    return {"V": V, "u": u, "p": p}


def hotelling_paired(deg1, deg2) -> dict:
    a1, a2 = np.deg2rad(deg1), np.deg2rad(deg2)
    X = np.cos(a2) - np.cos(a1)
    Y = np.sin(a2) - np.sin(a1)
    n = len(X)
    mx, my = float(X.mean()), float(Y.mean())
    cov = np.cov(np.vstack([X, Y]), ddof=1)
    diff = np.array([mx, my])
    T2 = float(n * diff @ np.linalg.inv(cov) @ diff)
    F = float(T2 * (n - 2) / (2 * (n - 1)))
    p = float(1.0 - stats.f.cdf(F, 2, n - 2))
    d_ang = ((np.asarray(deg2) - np.asarray(deg1) + 180.0) % 360.0) - 180.0
    return {
        "n": n,
        "F": F,
        "p": p,
        "med_diff_deg": float(np.median(d_ang)),
        "mean_diff_deg": float(np.mean(d_ang)),
    }


def fit_piecewise_3seg(lats: np.ndarray, y: np.ndarray) -> dict:
    X1 = np.column_stack([np.ones_like(lats), lats])
    b1 = np.linalg.lstsq(X1, y, rcond=None)[0]
    rss1 = float(np.sum((y - X1 @ b1) ** 2))
    n = len(y)
    aic1 = float(n * np.log(rss1 / n) + 2 * 2)
    bic1 = float(n * np.log(rss1 / n) + 2 * np.log(n))
    best = None
    for k1 in range(32, 38):
        for k2 in range(k1 + 2, 43):
            X3 = np.column_stack(
                [np.ones_like(lats), lats, np.maximum(0.0, lats - k1), np.maximum(0.0, lats - k2)]
            )
            b3 = np.linalg.lstsq(X3, y, rcond=None)[0]
            rss3 = float(np.sum((y - X3 @ b3) ** 2))
            aic3 = float(n * np.log(rss3 / n) + 2 * 6)
            bic3 = float(n * np.log(rss3 / n) + 6 * np.log(n))
            if best is None or rss3 < best["rss3"]:
                s1 = float(b3[1])
                s2 = float(b3[1] + b3[2])
                s3 = float(b3[1] + b3[2] + b3[3])
                best = {
                    "k1": k1,
                    "k2": k2,
                    "rss3": rss3,
                    "aic3": aic3,
                    "bic3": bic3,
                    "s1": s1,
                    "s2": s2,
                    "s3": s3,
                    "pred3": (X3 @ b3).tolist(),
                }
    F_stat = float(((rss1 - best["rss3"]) / 4.0) / (best["rss3"] / (n - 6)))
    p_F = float(1.0 - stats.f.cdf(F_stat, 4, n - 6))
    return {
        "n": n,
        "slope_lin": float(b1[1]),
        "rmse_lin": float(np.sqrt(rss1 / n)),
        "aic_lin": aic1,
        "bic_lin": bic1,
        "k1": best["k1"],
        "k2": best["k2"],
        "s1": best["s1"],
        "s2": best["s2"],
        "s3": best["s3"],
        "rmse_3seg": float(np.sqrt(best["rss3"] / n)),
        "aic_3seg": best["aic3"],
        "bic_3seg": best["bic3"],
        "dAIC": float(aic1 - best["aic3"]),
        "dBIC": float(bic1 - best["bic3"]),
        "F_conserv": F_stat,
        "p_conserv": p_F,
        "pred3": best["pred3"],
    }


def corr_loyo_perm(df: pd.DataFrame, ycol: str, xcol: str, rng, detrend: bool = True, n_perm: int = 1000) -> dict:
    cols = ["year", ycol] if xcol == "year" else ["year", ycol, xcol]
    sub = df[cols].dropna()
    t = sub["year"].values.astype(float)
    y = sub[ycol].values.astype(float)
    x = t.copy() if xcol == "year" else sub[xcol].values.astype(float)
    if detrend and xcol != "year":
        y_u = y - np.polyval(np.polyfit(t, y, 1), t)
        x_u = x - np.polyval(np.polyfit(t, x, 1), t)
    else:
        y_u, x_u = y, x
    sl, ic, r, p, _ = stats.linregress(x_u, y_u)
    preds = []
    for i in range(len(y_u)):
        m = np.arange(len(y_u)) != i
        s_i, c_i = np.polyfit(x_u[m], y_u[m], 1)
        preds.append(s_i * x_u[i] + c_i)
    preds = np.array(preds)
    loyo_r2 = float(1.0 - np.sum((y_u - preds) ** 2) / np.sum((y_u - y_u.mean()) ** 2))
    cnt = 0
    for _ in range(n_perm):
        rp = np.corrcoef(x_u, rng.permutation(y_u))[0, 1]
        if abs(rp) >= abs(r):
            cnt += 1
    p_perm = float((cnt + 1) / (n_perm + 1))
    return {
        "n": int(len(y_u)),
        "slope": float(sl),
        "r": float(r),
        "p": float(p),
        "p_perm": p_perm,
        "loyo_r2": loyo_r2,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    raw_dir = os.path.join(args.data_dir, "raw")
    cache_dir = os.path.join(args.data_dir, "cache")
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(cache_dir, exist_ok=True)

    rng = np.random.default_rng(SEED)
    sources = []

    RAW_FILES = [
        (
            "jn_1996_2020.csv",
            "https://raw.githubusercontent.com/RiesLabGU/Neupane_Larsen_PushPullFlow_Monarch/master/data/JourneyNorth/UWMadisonArb_JNorth_Project_MonarchsAndMilkweed_1996-2020.csv",
            "CC BY 4.0 (EDI edi.949.1 / Journey North, UW-Madison Arboretum)",
        ),
        (
            "ries_spring_env.csv",
            "https://raw.githubusercontent.com/RiesLabGU/Neupane_Larsen_PushPullFlow_Monarch/master/data/envir/spring_env_vars.csv",
            "Public research repo (RiesLabGU / Neupane et al.)",
        ),
        (
            "ries_summer_env.csv",
            "https://raw.githubusercontent.com/RiesLabGU/Neupane_Larsen_PushPullFlow_Monarch/master/data/envir/summer_env_vars.csv",
            "Public research repo (RiesLabGU / Neupane et al.)",
        ),
        (
            "shively_moore_2024.xlsx",
            "https://scholar.uc.edu/downloads/44558g16s?locale=en",
            "CC BY 4.0 (Scholar@UC DOI: 10.7945/1qbt-dm02, Shively-Moore et al.)",
        ),
        (
            "talla_flight.csv",
            "https://zenodo.org/api/records/4142393/files/Talla_East_West_North_America_Monarch_Genomics_Flight_And_Wing_Morphology_Data.csv/content",
            "CC0 1.0 (Zenodo 4142393 / Dryad, Talla et al. 2020)",
        ),
        (
            "talla_expr.csv",
            "https://zenodo.org/api/records/4142393/files/Talla_East_West_North_America_Monarch_Genomics_Gene_Expression_Data.csv/content",
            "CC0 1.0 (Zenodo 4142393 / Dryad, Talla et al. 2020)",
        ),
    ]

    for fname, url, lic in RAW_FILES:
        sz, h = ensure_download(url, os.path.join(raw_dir, fname))
        sources.append({"name": fname, "url": url, "bytes": sz, "sha256": h, "license": lic})

    # NASA POWER MERRA-2 (5 US corridor stations + 2 Trans-Mexican Volcanic Belt stations -> ~7.5 MB total)
    CORRIDOR_5 = [
        ("SanAntonio_TX", 29.42, -98.49),
        ("Dallas_TX", 32.78, -96.80),
        ("Tulsa_OK", 36.15, -95.99),
        ("StLouis_MO", 38.63, -90.20),
        ("DesMoines_IA", 41.59, -93.62),
    ]
    cor_path = os.path.join(cache_dir, "power_corridor_1996_2020.json")
    if not os.path.exists(cor_path):
        cor_out = {}
        for nm, la, lo in CORRIDOR_5:
            cor_out[nm] = fetch_nasa_power(la, lo, "19960101", "20201231", "T2M,T2M_MAX,T2M_MIN,PRECTOTCORR,WS50M,WD50M,RH2M")
            time.sleep(0.2)
        with open(cor_path, "w", encoding="utf-8") as f:
            json.dump(cor_out, f)
    with open(cor_path, "r", encoding="utf-8") as f:
        pwr_cor = json.load(f)
    # Use the deterministic 5-station corridor subset even if cache has 6th station
    pwr_cor_5 = {k: pwr_cor[k] for k, _, _ in CORRIDOR_5}
    cor_canon_bytes = json.dumps(pwr_cor_5, sort_keys=True).encode("utf-8")
    sources.append(
        {
            "name": "NASA_POWER_MERRA2_US_Corridor_5st_1996_2020",
            "url": "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=T2M,T2M_MAX,T2M_MIN,PRECTOTCORR,WS50M,WD50M,RH2M&community=AG&start=19960101&end=20201231&format=JSON",
            "bytes": len(cor_canon_bytes),
            "sha256": hashlib.sha256(cor_canon_bytes).hexdigest(),
            "license": "Public Domain (NASA Langley POWER / MERRA-2)",
        }
    )

    MBBR_2 = [
        ("MBBR_Core", 19.592, -100.268),
        ("Huetamo_Low", 18.630, -100.900),
    ]
    mb_path = os.path.join(cache_dir, "power_mbbr_1994_2025.json")
    if not os.path.exists(mb_path):
        mb_out = {}
        for nm, la, lo in MBBR_2:
            mb_out[nm] = fetch_nasa_power(la, lo, "19940101", "20251231", "T2M,T2M_MAX,T2M_MIN,PRECTOTCORR,RH2M,WS10M")
            time.sleep(0.2)
        with open(mb_path, "w", encoding="utf-8") as f:
            json.dump(mb_out, f)
    with open(mb_path, "r", encoding="utf-8") as f:
        pwr_mb_all = json.load(f)
    pwr_mb_2 = {k: pwr_mb_all[k] for k, _, _ in MBBR_2}
    mb_canon_bytes = json.dumps(pwr_mb_2, sort_keys=True).encode("utf-8")
    sources.append(
        {
            "name": "NASA_POWER_MERRA2_Mexico_MBBR_Transect_1994_2025",
            "url": "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=T2M,T2M_MAX,T2M_MIN,PRECTOTCORR,RH2M,WS10M&community=AG&start=19940101&end=20251231&format=JSON",
            "bytes": len(mb_canon_bytes),
            "sha256": hashlib.sha256(mb_canon_bytes).hexdigest(),
            "license": "Public Domain (NASA Langley POWER / MERRA-2)",
        }
    )

    # Open-Meteo Elevation API (6 MBBR landmarks, < 1 KB)
    el_path = os.path.join(cache_dir, "mbbr_dem_elevations.json")
    MBBR_PTS = [
        ("Zitacuaro_Valley", 19.436, -100.357),
        ("Angangueo_Town", 19.620, -100.285),
        ("ElRosario_Sanctuary", 19.592, -100.268),
        ("SierraChincua_Sanctuary", 19.669, -100.278),
        ("CerroPelon_Sanctuary", 19.392, -100.262),
        ("NevadoToluca_HighPeak", 19.108, -99.758),
    ]
    el_url = (
        "https://api.open-meteo.com/v1/elevation?latitude="
        + ",".join(str(p[1]) for p in MBBR_PTS)
        + "&longitude="
        + ",".join(str(p[2]) for p in MBBR_PTS)
    )
    sz_el, h_el = ensure_download(el_url, el_path)
    with open(el_path, "r", encoding="utf-8") as f:
        el_json = json.load(f)
    dem_elevs = {nm: float(ev) for (nm, _, _), ev in zip(MBBR_PTS, el_json["elevation"])}
    sources.append(
        {
            "name": "OpenMeteo_DEM_MBBR_Elevations",
            "url": el_url,
            "bytes": sz_el,
            "sha256": h_el,
            "license": "CC BY 4.0 (Open-Meteo / Copernicus GLO-90 DEM)",
        }
    )

    # =========================================================================
    # PILLAR 1: JOURNEY NORTH MULTI-GENERATION SPRING RELAY & CLIMATE DRIVERS
    # =========================================================================
    jn = pd.read_csv(os.path.join(raw_dir, "jn_1996_2020.csv"), low_memory=False)
    jn["date"] = pd.to_datetime(jn["sighting_date"], errors="coerce")
    jn["year"] = jn["date"].dt.year
    jn["month"] = jn["date"].dt.month
    jn["doy"] = jn["date"].dt.dayofyear
    jn["lat"] = pd.to_numeric(jn["latitude"], errors="coerce")
    jn["lon"] = pd.to_numeric(jn["longitude"], errors="coerce")

    ena = jn.dropna(subset=["date", "lat", "lon"])
    ena = ena[(ena["lon"] >= -105) & (ena["lon"] <= -60) & (ena["lat"] >= 24) & (ena["lat"] <= 50)]
    ena = ena[~((ena["lat"] < 28) & (ena["lon"] > -84))].copy()
    ena["lat_bin"] = np.floor(ena["lat"]).astype(int)
    ena["lon_bin"] = np.floor(ena["lon"]).astype(int)

    spr = ena[(ena["doy"] >= 60) & (ena["doy"] <= 195)].copy()
    fall = ena[(ena["doy"] >= 215) & (ena["doy"] <= 335)].copy()

    def build_lat_profile(df, cats, agg="min", y0=2001, y1=2020):
        sub = df[(df["year"] >= y0) & (df["year"] <= y1) & (df["species"].isin(cats))]
        cell = sub.groupby(["year", "lat_bin", "lon_bin"])["doy"].agg(agg).reset_index()
        out = (
            cell.groupby("lat_bin")["doy"]
            .agg(["count", "median", lambda s: np.percentile(s, 25), lambda s: np.percentile(s, 75)])
            .reset_index()
        )
        out.columns = ["lat_bin", "n_cells", "q50", "q25", "q75"]
        return out, cell

    p_ad, c_ad = build_lat_profile(spr, ["Monarch Adult (FIRST sighted)"], "min", 2001, 2020)
    p_mw, c_mw = build_lat_profile(spr, ["Milkweed (FIRST sighted)"], "min", 2001, 2020)
    p_eg, c_eg = build_lat_profile(spr, ["Monarch Egg (FIRST sighted)", "Monarch Egg Sighted"], "min", 2001, 2020)
    p_la, c_la = build_lat_profile(spr, ["Monarch Larva (FIRST sighted)", "Monarch Larva Sighted"], "min", 2001, 2020)
    p_fr, c_fr = build_lat_profile(fall, ["Monarch Fall Roost"], "median", 2001, 2020)
    p_pk, c_pk = build_lat_profile(fall, ["Monarch PEAK Migration"], "median", 2001, 2020)

    prof = pd.DataFrame({"lat_bin": range(28, 46)})
    for nm, dfp in [("ad", p_ad), ("mw", p_mw), ("eg", p_eg), ("la", p_la), ("fr", p_fr), ("pk", p_pk)]:
        prof = prof.merge(
            dfp[["lat_bin", "n_cells", "q50", "q25", "q75"]].rename(
                columns={"n_cells": f"{nm}_nc", "q50": f"{nm}_q50", "q25": f"{nm}_q25", "q75": f"{nm}_q75"}
            ),
            on="lat_bin",
            how="left",
        )
    prof["ad_step_d_per_deg"] = prof["ad_q50"].diff()
    prof["mw_step_d_per_deg"] = prof["mw_q50"].diff()
    prof["ad_minus_mw_days"] = prof["ad_q50"] - prof["mw_q50"]
    prof["la_minus_eg_days"] = prof["la_q50"] - prof["eg_q50"]
    prof["pk_south_step_d_per_deg"] = -prof["pk_q50"].diff()
    prof.to_csv(os.path.join(args.out_dir, "spring_relay_latitude_profile.csv"), index=False)

    piecewise_res = {}
    for nm, col in [
        ("Spring_Adult_FIRST", "ad_q50"),
        ("Spring_Milkweed_FIRST", "mw_q50"),
        ("Spring_Egg_ALL", "eg_q50"),
        ("Spring_Larva_ALL", "la_q50"),
        ("Fall_Roost_1gen", "fr_q50"),
        ("Fall_PEAK_1gen", "pk_q50"),
    ]:
        sub = prof.dropna(subset=[col])
        piecewise_res[nm] = fit_piecewise_3seg(sub["lat_bin"].values.astype(float), sub[col].values.astype(float))

    # Year-by-year zone slopes (2001-2020)
    def zone_slope(cell_df, yr, lo, hi):
        sub = cell_df[(cell_df["year"] == yr) & (cell_df["lat_bin"] >= lo) & (cell_df["lat_bin"] <= hi)]
        b = sub.groupby("lat_bin")["doy"].median().reset_index()
        if len(b) < 4:
            return np.nan
        return float(stats.linregress(b["lat_bin"], b["doy"]).slope)

    zrows = []
    for yr in range(2001, 2021):
        pk_t = zone_slope(c_pk, yr, 36, 40)
        zrows.append(
            {
                "year": yr,
                "ad_south": zone_slope(c_ad, yr, 28, 36),
                "ad_trans": zone_slope(c_ad, yr, 36, 40),
                "ad_north": zone_slope(c_ad, yr, 40, 45),
                "mw_south": zone_slope(c_mw, yr, 28, 36),
                "mw_trans": zone_slope(c_mw, yr, 36, 40),
                "mw_north": zone_slope(c_mw, yr, 40, 45),
                "pk_trans": -pk_t if not np.isnan(pk_t) else np.nan,
            }
        )
    zdf = pd.DataFrame(zrows)
    zone_summary = {}
    for col in ["ad_south", "ad_trans", "ad_north", "mw_south", "mw_trans", "mw_north", "pk_trans"]:
        v = zdf[col].dropna()
        zone_summary[col] = {
            "n": int(len(v)),
            "median_d_per_deg": float(v.median()),
            "iqr_lo": float(v.quantile(0.25)),
            "iqr_hi": float(v.quantile(0.75)),
            "speed_km_per_day": float(111.1 / v.median()),
        }
    zone_paired = {}
    for a, b, key in [
        ("ad_trans", "ad_south", "adult_trans_vs_south"),
        ("ad_trans", "ad_north", "adult_trans_vs_north"),
        ("ad_trans", "mw_trans", "trans_adult_vs_milkweed"),
        ("mw_trans", "mw_south", "milkweed_trans_vs_south"),
        ("mw_trans", "mw_north", "milkweed_trans_vs_north"),
        ("ad_trans", "pk_trans", "trans_spring_adult_vs_fall_peak"),
    ]:
        pair = zdf[[a, b]].dropna()
        w_stat, p_val = stats.wilcoxon(pair[a], pair[b])
        zone_paired[key] = {
            "n": int(len(pair)),
            "med_diff_d_per_deg": float(np.median(pair[a] - pair[b])),
            "frac_gt": float((pair[a] > pair[b]).mean()),
            "wilcoxon_p": float(p_val),
        }

    # Annual phenology (1998-2020) coupled with 5-station NASA POWER MERRA-2
    def extract_station(d):
        p = d["properties"]["parameter"]
        dts = sorted(p["T2M"].keys())
        df = pd.DataFrame(
            {
                "date": pd.to_datetime(dts),
                "T2M": [p["T2M"][k] for k in dts],
                "TMAX": [p["T2M_MAX"][k] for k in dts],
                "TMIN": [p["T2M_MIN"][k] for k in dts],
                "WS50": [p["WS50M"][k] for k in dts],
                "WD50": [p["WD50M"][k] for k in dts],
            }
        )
        df["year"] = df["date"].dt.year
        df["month"] = df["date"].dt.month
        df["doy"] = df["date"].dt.dayofyear
        df["V50"] = -df["WS50"] * np.cos(np.deg2rad(df["WD50"]))
        df["gdd"] = np.maximum(0.0, np.clip((df["TMAX"] + df["TMIN"]) / 2.0, 11.5, 33.0) - 11.5)
        return df

    st_dfs = {nm: extract_station(d) for nm, d in pwr_cor_5.items()}

    def annual_pheno(df, cats, lat_lo, lat_hi, y0, y1):
        sub = df[(df["year"] >= y0) & (df["year"] <= y1) & (df["species"].isin(cats)) & (df["lat"] >= lat_lo) & (df["lat"] < lat_hi)]
        rows = []
        for yr in range(y0, y1 + 1):
            s = sub[sub["year"] == yr]
            if len(s) < 5:
                rows.append({"year": yr, "n": len(s), "raw_min": np.nan, "q50_1d": np.nan})
                continue
            cell = s.groupby(["lat_bin", "lon_bin"])["doy"].min().reset_index()
            rows.append({"year": yr, "n": int(len(s)), "raw_min": float(s["doy"].min()), "q50_1d": float(np.percentile(cell["doy"], 50))})
        return pd.DataFrame(rows)

    ad_tx = annual_pheno(spr, ["Monarch Adult (FIRST sighted)"], 28, 34, 1998, 2020)
    ad_nor = annual_pheno(spr, ["Monarch Adult (FIRST sighted)"], 39, 45, 1998, 2020)
    mw_nor = annual_pheno(spr, ["Milkweed (FIRST sighted)"], 39, 45, 2001, 2020)

    clim_rows = []
    for yr in range(1998, 2021):
        tx = pd.concat([st_dfs["SanAntonio_TX"], st_dfs["Dallas_TX"]])
        tx_y = tx[tx["year"] == yr]
        mid = pd.concat([st_dfs["Tulsa_OK"], st_dfs["StLouis_MO"]])
        mid_y = mid[mid["year"] == yr]
        nor_y = st_dfs["DesMoines_IA"][st_dfs["DesMoines_IA"]["year"] == yr]
        all_y = pd.concat([tx_y, mid_y, nor_y])

        dt_tx = (
            pd.concat([st_dfs["Dallas_TX"][st_dfs["Dallas_TX"]["year"] == yr], st_dfs["Tulsa_OK"][st_dfs["Tulsa_OK"]["year"] == yr]])
            .groupby("doy")["gdd"]
            .mean()
        )
        cum_fix = dt_tx.loc[80:].cumsum()
        gdd_fix = int(cum_fix[cum_fix >= 330.0].index[0])

        clim_rows.append(
            {
                "year": yr,
                "TX_Mar_T": float(tx_y[tx_y["month"] == 3]["T2M"].mean()),
                "TX_Mar_V50": float(tx_y[tx_y["month"] == 3]["V50"].mean()),
                "TX_MarApr_V50": float(tx_y[tx_y["month"].isin([3, 4])]["V50"].mean()),
                "Mid_AprMay_T": float(mid_y[mid_y["month"].isin([4, 5])]["T2M"].mean()),
                "Mid_AprMay_V50": float(mid_y[mid_y["month"].isin([4, 5])]["V50"].mean()),
                "Corridor_MarMay_T": float(all_y[all_y["month"].isin([3, 4, 5])]["T2M"].mean()),
                "OctNov_T_CTL": float(all_y[all_y["month"].isin([10, 11])]["T2M"].mean()),
                "OctNov_V50_CTL": float(mid_y[mid_y["month"].isin([10, 11])]["V50"].mean()),
                "GDD330_fixed_DOY": gdd_fix,
            }
        )
    cdf = pd.DataFrame(clim_rows)

    ann = ad_tx[["year", "n", "q50_1d"]].rename(columns={"n": "n_ad_tx", "q50_1d": "ad_tx_q50"})
    ann = ann.merge(
        ad_nor[["year", "n", "raw_min", "q50_1d"]].rename(
            columns={"n": "n_ad_nor", "raw_min": "ad_nor_min", "q50_1d": "ad_nor_q50"}
        ),
        on="year",
    )
    ann = ann.merge(mw_nor[["year", "n", "q50_1d"]].rename(columns={"n": "n_mw_nor", "q50_1d": "mw_nor_q50"}), on="year", how="left")
    ann = ann.merge(cdf, on="year")

    dyn_gdd = []
    for _, r in ann.iterrows():
        yr = int(r["year"])
        t0 = int(round(r["ad_tx_q50"]))
        dt_tx = (
            pd.concat([st_dfs["Dallas_TX"][st_dfs["Dallas_TX"]["year"] == yr], st_dfs["Tulsa_OK"][st_dfs["Tulsa_OK"]["year"] == yr]])
            .groupby("doy")["gdd"]
            .mean()
        )
        cum = dt_tx.loc[t0:].cumsum()
        dyn_gdd.append(int(cum[cum >= 330.0].index[0]))
    ann["GDD330_dynamic_DOY"] = dyn_gdd
    ann["lag_nor_ad_minus_mw"] = ann["ad_nor_q50"] - ann["mw_nor_q50"]
    ann.to_csv(os.path.join(args.out_dir, "spring_relay_annual_climate_1998_2020.csv"), index=False)

    driver_tests = {
        "G0_TX_vs_MarT": corr_loyo_perm(ann, "ad_tx_q50", "TX_Mar_T", rng),
        "G0_TX_vs_MarV50": corr_loyo_perm(ann, "ad_tx_q50", "TX_Mar_V50", rng),
        "CTL_G0_TX_vs_OctNovT": corr_loyo_perm(ann, "ad_tx_q50", "OctNov_T_CTL", rng),
        "G1_Nor_vs_CorridorT": corr_loyo_perm(ann, "ad_nor_q50", "Corridor_MarMay_T", rng),
        "G1_Nor_vs_MidAprMayT": corr_loyo_perm(ann, "ad_nor_q50", "Mid_AprMay_T", rng),
        "G1_Nor_vs_GDD_fixed": corr_loyo_perm(ann, "ad_nor_q50", "GDD330_fixed_DOY", rng),
        "G1_Nor_vs_GDD_dynamic": corr_loyo_perm(ann, "ad_nor_q50", "GDD330_dynamic_DOY", rng),
        "G1_Nor_vs_MidAprMayV50": corr_loyo_perm(ann, "ad_nor_q50", "Mid_AprMay_V50", rng),
        "G1_Nor_vs_TXMarAprV50": corr_loyo_perm(ann, "ad_nor_q50", "TX_MarApr_V50", rng),
        "CTL_G1_Nor_vs_OctNovT": corr_loyo_perm(ann, "ad_nor_q50", "OctNov_T_CTL", rng),
        "CTL_G1_Nor_vs_OctNovV50": corr_loyo_perm(ann, "ad_nor_q50", "OctNov_V50_CTL", rng),
        "MW_Nor_vs_CorridorT": corr_loyo_perm(ann, "mw_nor_q50", "Corridor_MarMay_T", rng),
        "CTL_MW_Nor_vs_OctNovT": corr_loyo_perm(ann, "mw_nor_q50", "OctNov_T_CTL", rng),
        "Coupling_G1_vs_MW": corr_loyo_perm(ann, "ad_nor_q50", "mw_nor_q50", rng),
        "Mismatch_vs_CorridorT": corr_loyo_perm(ann, "lag_nor_ad_minus_mw", "Corridor_MarMay_T", rng),
        "Mismatch_20yr_trend": corr_loyo_perm(ann, "lag_nor_ad_minus_mw", "year", rng, detrend=False),
        "No2012_G1_vs_CorridorT": corr_loyo_perm(ann[ann["year"] != 2012], "ad_nor_q50", "Corridor_MarMay_T", rng),
        "No2012_MW_vs_CorridorT": corr_loyo_perm(ann[ann["year"] != 2012], "mw_nor_q50", "Corridor_MarMay_T", rng),
        "No2012_G0_vs_MarT": corr_loyo_perm(ann[ann["year"] != 2012], "ad_tx_q50", "TX_Mar_T", rng),
        "No2012_G0_vs_MarV50": corr_loyo_perm(ann[ann["year"] != 2012], "ad_tx_q50", "TX_Mar_V50", rng),
    }

    # Multivariate OLS for G0 TX (T + V50) & G1 North (T + V50), detrended
    def mv_detrended_ols(df, ycol, x1, x2):
        s = df[["year", ycol, x1, x2]].dropna().copy()
        t = s["year"].values.astype(float)
        for c in [ycol, x1, x2]:
            s[c] = s[c].values - np.polyval(np.polyfit(t, s[c].values, 1), t)
        X = np.column_stack([np.ones(len(s)), s[x1].values, s[x2].values])
        y = s[ycol].values
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        res = y - X @ b
        s2 = float(np.sum(res**2) / (len(y) - 3))
        se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
        tv = b / se
        pv = 2 * (1 - stats.t.cdf(np.abs(tv), len(y) - 3))
        r2 = float(1.0 - np.sum(res**2) / np.sum((y - y.mean()) ** 2))
        preds = [float(X[i] @ np.linalg.lstsq(X[np.arange(len(y)) != i], y[np.arange(len(y)) != i], rcond=None)[0]) for i in range(len(y))]
        loyo = float(1.0 - np.sum((y - np.array(preds)) ** 2) / np.sum((y - y.mean()) ** 2))
        return {
            "n": int(len(y)),
            "R2": r2,
            "LOYO_R2": loyo,
            x1: {"beta": float(b[1]), "t": float(tv[1]), "p": float(pv[1])},
            x2: {"beta": float(b[2]), "t": float(tv[2]), "p": float(pv[2])},
        }

    mv_g0 = mv_detrended_ols(ann, "ad_tx_q50", "TX_Mar_T", "TX_Mar_V50")
    mv_g1 = mv_detrended_ols(ann, "ad_nor_q50", "Corridor_MarMay_T", "Mid_AprMay_V50")

    # Journey North observer effort stationary null (1998-2020, 39-45N)
    pool_nor = spr[(spr["year"] >= 2015) & (spr["species"] == "Monarch Adult (FIRST sighted)") & (spr["lat"] >= 39) & (spr["lat"] < 45)]["doy"].values
    ns_vec = ann["n_ad_nor"].values.astype(int)
    yrs_vec = ann["year"].values.astype(float)
    null_sl = [stats.linregress(yrs_vec, [rng.choice(pool_nor, size=k, replace=True).min() for k in ns_vec]).slope * 10.0 for _ in range(500)]
    sl_raw_min = stats.linregress(yrs_vec, ann["ad_nor_min"].values)
    sl_q50_ad = stats.linregress(yrs_vec, ann["ad_nor_q50"].values)
    mw_sub = ann.dropna(subset=["mw_nor_q50"])
    sl_q50_mw = stats.linregress(mw_sub["year"].values, mw_sub["mw_nor_q50"].values)

    # RiesLabGU 2007 vs 2008 exact duplicate audit
    rs = pd.read_csv(os.path.join(raw_dir, "ries_spring_env.csv"))
    rsu = pd.read_csv(os.path.join(raw_dir, "ries_summer_env.csv"))
    eq_sp = [c for c in rs.columns if c != "Year" and rs.loc[rs["Year"] == 2007, c].values[0] == rs.loc[rs["Year"] == 2008, c].values[0]]
    eq_su = [c for c in rsu.columns if c != "Year" and rsu.loc[rsu["Year"] == 2007, c].values[0] == rsu.loc[rsu["Year"] == 2008, c].values[0]]
    dal = st_dfs["Dallas_TX"]
    dal_m3 = dal[dal["month"] == 3].groupby("year")[["T2M", "V50"]].mean()
    ries_audit = {
        "spring_identical_2007_2008_cols": eq_sp,
        "summer_identical_2007_2008_cols": eq_su,
        "merra2_dallas_mar_2007": {"T2M_C": float(dal_m3.loc[2007, "T2M"]), "V50_ms": float(dal_m3.loc[2007, "V50"])},
        "merra2_dallas_mar_2008": {"T2M_C": float(dal_m3.loc[2008, "T2M"]), "V50_ms": float(dal_m3.loc[2008, "V50"])},
    }

    # =========================================================================
    # PILLAR 2: SHIVELY-MOORE (2024) GEOMAGNETIC COMPASS & COLD RECALIBRATION
    # =========================================================================
    wb = openpyxl.load_workbook(os.path.join(raw_dir, "shively_moore_2024.xlsx"), data_only=True)
    ws_m = wb["Master"]
    m_rows = [row[:9] for i, row in enumerate(ws_m.iter_rows(values_only=True), 1) if i >= 3 and row[0] is not None]
    df_m = pd.DataFrame(m_rows, columns=["code", "sex", "date_caught", "date_died", "a_3DS", "a_OWS", "a_3DN", "group", "a_post"])
    n_w_tot = int((df_m["group"] == "Winter").sum())
    n_w_surv = int(df_m[df_m["group"] == "Winter"]["a_post"].notna().sum())
    n_f_tot = int((df_m["group"] == "Fall").sum())
    n_f_surv = int(df_m[df_m["group"] == "Fall"]["a_post"].notna().sum())
    or_surv, p_surv = stats.fisher_exact([[n_w_surv, n_w_tot - n_w_surv], [n_f_surv, n_f_tot - n_f_surv]])

    ws_d = wb["Data"]
    d_rows = [row[:8] for i, row in enumerate(ws_d.iter_rows(values_only=True), 1) if 5 <= i <= 31 and row[1] is not None]
    df_d = pd.DataFrame(d_rows, columns=["idx", "code", "sex", "a_3DS", "a_OWS", "a_3DN", "treat", "a_post"])
    rm = df_d.dropna(subset=["a_3DS", "a_OWS", "a_3DN"]).copy()

    rm_stats = {c: circ_stats(rm[c].values) for c in ["a_3DS", "a_OWS", "a_3DN"]}
    rm_paired = {}
    for c1, c2 in [("a_3DS", "a_OWS"), ("a_OWS", "a_3DN"), ("a_3DS", "a_3DN")]:
        ht = hotelling_paired(rm[c1].values, rm[c2].values)
        d_ang = ((rm[c2].values - rm[c1].values + 180.0) % 360.0) - 180.0
        signs = rng.choice([-1, 1], size=(10000, len(d_ang)))
        p_swap = float((np.sum(np.abs((signs * d_ang).mean(axis=1)) >= abs(d_ang.mean())) + 1) / 10001.0)
        ht["swap_perm_p"] = p_swap
        rm_paired[f"{c1}_vs_{c2}"] = ht

    cold_df = df_d[(df_d["treat"] == "Cold") & df_d["a_post"].notna()]
    fall_df = df_d[(df_d["treat"] == "Fall") & df_d["a_post"].notna()]
    pre_cold, post_cold = cold_df["a_3DN"].values.astype(float), cold_df["a_post"].values.astype(float)
    pre_fall, post_fall = fall_df["a_3DN"].values.astype(float), fall_df["a_post"].values.astype(float)

    # Permutations for Cold & Fall pre->post and between-group
    def sign_perm_2s(vals):
        signs = rng.choice([-1, 1], size=(10000, len(vals)))
        return float((np.sum(np.abs((signs * vals).mean(axis=1)) >= abs(vals.mean())) + 1) / 10001.0)

    d_cold = ((post_cold - pre_cold + 180.0) % 360.0) - 180.0
    d_fall = ((post_fall - pre_fall + 180.0) % 360.0) - 180.0
    dn_cold = np.sin(np.deg2rad(post_cold)) - np.sin(np.deg2rad(pre_cold))
    dn_fall = np.sin(np.deg2rad(post_fall)) - np.sin(np.deg2rad(pre_fall))

    # Between-group 10,000 permutations (Northward projection & 2D resultant distance)
    proj_c, proj_f = np.sin(np.deg2rad(post_cold)), np.sin(np.deg2rad(post_fall))
    obs_dn_grp = float(proj_c.mean() - proj_f.mean())
    all_p = np.concatenate([proj_c, proj_f])
    c_n = sum(1 for _ in range(10000) if (lambda pp: pp[: len(proj_c)].mean() - pp[len(proj_c) :].mean())(rng.permutation(all_p)) >= obs_dn_grp)
    p_grp_N_1s = float((c_n + 1) / 10001.0)

    def mvec(deg):
        r = np.deg2rad(deg)
        return np.array([np.cos(r).mean(), np.sin(r).mean()])

    obs_vdist = float(np.linalg.norm(mvec(post_cold) - mvec(post_fall)))
    all_deg = np.concatenate([post_cold, post_fall])
    c_v = sum(1 for _ in range(10000) if (lambda pdg: np.linalg.norm(mvec(pdg[: len(post_cold)]) - mvec(pdg[len(post_cold) :])))(rng.permutation(all_deg)) >= obs_vdist)
    p_grp_2d = float((c_v + 1) / 10001.0)
    _, p_did_mw = stats.mannwhitneyu(dn_cold, dn_fall, alternative="two-sided")

    pillar2 = {
        "survival_natural_experiment": {
            "cold_survived": n_w_surv,
            "cold_assigned": n_w_tot,
            "cold_rate": float(n_w_surv / n_w_tot),
            "fall_survived": n_f_surv,
            "fall_assigned": n_f_tot,
            "fall_rate": float(n_f_surv / n_f_tot),
            "fisher_OR": float(or_surv),
            "fisher_p": float(p_surv),
        },
        "repeated_measures_n23": rm_stats,
        "repeated_measures_paired": rm_paired,
        "cold_n10": {
            "pre": circ_stats(pre_cold),
            "post": circ_stats(post_cold),
            "hotelling": hotelling_paired(pre_cold, post_cold),
            "vtest_target_0deg": v_test(post_cold, 0.0),
            "vtest_target_90deg_north": v_test(post_cold, 90.0),
            "vtest_target_270deg_south": v_test(post_cold, 270.0),
            "sign_perm_shift_p": sign_perm_2s(d_cold),
            "sign_perm_deltaNorth_p": sign_perm_2s(dn_cold),
            "n_in_northern_hemisphere": int(np.sum((post_cold > 0) & (post_cold < 180))),
            "n_remaining_equatorial": int(np.sum((post_cold >= 270) | (post_cold == 0))),
        },
        "fall_n4": {
            "pre": circ_stats(pre_fall),
            "post": circ_stats(post_fall),
            "hotelling": hotelling_paired(pre_fall, post_fall),
            "vtest_target_0deg": v_test(post_fall, 0.0),
            "vtest_target_90deg_north": v_test(post_fall, 90.0),
            "sign_perm_shift_p": sign_perm_2s(d_fall),
        },
        "between_group_power_audit": {
            "cold_north_proj": float(proj_c.mean()),
            "fall_north_proj": float(proj_f.mean()),
            "perm_1s_north_p": p_grp_N_1s,
            "vec_dist_2d": obs_vdist,
            "perm_2s_vec_p": p_grp_2d,
            "did_deltaNorth_mw_p": float(p_did_mw),
        },
    }

    # =========================================================================
    # PILLAR 3A: MBBR MEXICO OVERWINTERING ELEVATION MICROCLIMATE (1994-2024)
    # =========================================================================
    e_lo = float(pwr_mb_2["Huetamo_Low"]["geometry"]["coordinates"][2])
    e_hi = float(pwr_mb_2["MBBR_Core"]["geometry"]["coordinates"][2])
    t_lo = float(np.mean([v for k, v in pwr_mb_2["Huetamo_Low"]["properties"]["parameter"]["T2M"].items() if k[4:6] in ("11", "12", "01", "02", "03") and v > -900]))
    t_hi = float(np.mean([v for k, v in pwr_mb_2["MBBR_Core"]["properties"]["parameter"]["T2M"].items() if k[4:6] in ("11", "12", "01", "02", "03") and v > -900]))
    lapse_c_per_m = (t_hi - t_lo) / (e_hi - e_lo)

    pm = pwr_mb_2["MBBR_Core"]["properties"]["parameter"]
    dts_m = sorted(pm["T2M"].keys())
    df_mb = pd.DataFrame(
        {
            "ymd": dts_m,
            "T2M": [pm["T2M"][k] for k in dts_m],
            "TMAX": [pm["T2M_MAX"][k] for k in dts_m],
            "TMIN": [pm["T2M_MIN"][k] for k in dts_m],
            "PCP": [pm["PRECTOTCORR"][k] for k in dts_m],
            "RH": [pm["RH2M"][k] for k in dts_m],
        }
    )
    df_mb["date"] = pd.to_datetime(df_mb["ymd"])
    df_mb["year"] = df_mb["date"].dt.year
    df_mb["month"] = df_mb["date"].dt.month
    df_mb["wseason"] = np.where(df_mb["month"].isin([11, 12]), df_mb["year"], np.where(df_mb["month"].isin([1, 2, 3]), df_mb["year"] - 1, -1))
    wdf = df_mb[(df_mb["wseason"] >= 1994) & (df_mb["wseason"] <= 2024)].copy()

    # El Rosario 3171 m positive control (Jan 2002 freeze-rain event & 31-winter hits)
    el_rosario_m = dem_elevs["ElRosario_Sanctuary"]
    dT_ros = lapse_c_per_m * (el_rosario_m - e_hi)
    wdf["Tmean_ros"] = wdf["T2M"] + dT_ros
    wdf["Tmin_ros"] = wdf["TMIN"] + dT_ros
    wdf["Tmax_ros"] = wdf["TMAX"] + dT_ros

    w_yr = wdf.groupby("wseason").agg(
        Tmean=("Tmean_ros", "mean"),
        Tmin=("Tmin_ros", "mean"),
        Tmax=("Tmax_ros", "mean"),
        Tmin_abs=("Tmin_ros", "min"),
        PCP_sum=("PCP", "sum"),
        wet_freeze_days=("Tmin_ros", lambda s: int(((s <= 0.0) & (wdf.loc[s.index, "PCP"] >= 5.0)).sum())),
    ).reset_index()

    s_yr = df_mb[(df_mb["year"] >= 1994) & (df_mb["year"] <= 2024) & (df_mb["month"].isin([6, 7, 8]))].groupby("year").agg(
        Tmean=("T2M", "mean"), Tmin=("TMIN", "mean"), Tmax=("TMAX", "mean")
    ).reset_index()

    mbbr_trends = {}
    for seas, dff, yc in [("winter_NovMar", w_yr, "wseason"), ("summer_JunAug", s_yr, "year")]:
        mbbr_trends[seas] = {}
        for var in ["Tmean", "Tmin", "Tmax"]:
            sl, _, r, pv, _ = stats.linregress(dff[yc], dff[var])
            mbbr_trends[seas][var] = {
                "slope_C_per_dec": float(sl * 10.0),
                "r": float(r),
                "p": float(pv),
                "elev_shift_m_per_dec_emp": float(-sl * 10.0 / lapse_c_per_m),
                "elev_shift_m_per_dec_std65": float(sl * 10.0 / 0.0065),
            }

    jan2002 = wdf[(wdf["ymd"] >= "20020112") & (wdf["ymd"] <= "20020116")][["ymd", "Tmean_ros", "Tmin_ros", "Tmax_ros", "PCP", "RH"]].to_dict(orient="records")
    wf_winters = w_yr[w_yr["wet_freeze_days"] > 0][["wseason", "wet_freeze_days", "Tmin_abs", "PCP_sum"]].to_dict(orient="records")

    el_rows = []
    for el in range(2400, 3800, 100):
        dT = lapse_c_per_m * (el - e_hi)
        row = {"elev_m": el}
        for tag, y0, y1 in [("early_1994_2008", 1994, 2008), ("recent_2010_2024", 2010, 2024)]:
            sub = wdf[(wdf["wseason"] >= y0) & (wdf["wseason"] <= y1)]
            ny = y1 - y0 + 1
            tm = sub["T2M"] + dT
            tn = sub["TMIN"] + dT
            tx = sub["TMAX"] + dT
            row[f"{tag}_Tmean"] = float(tm.mean())
            row[f"{tag}_wet_freeze_d"] = float(((sub["PCP"] >= 5.0) & (tn <= 0.0)).sum() / ny)
            row[f"{tag}_freeze_m4_d"] = float((tn <= -4.0).sum() / ny)
            row[f"{tag}_warm_18C_d"] = float((tx >= 18.0).sum() / ny)
            row[f"{tag}_cold_recal_4C_d"] = float((tn <= 4.0).sum() / ny)
            row[f"{tag}_lipid_met_Q10"] = float((2.5 ** ((tm - 8.0) / 10.0)).mean())
        el_rows.append(row)
    eldf = pd.DataFrame(el_rows)
    eldf.to_csv(os.path.join(args.out_dir, "mbbr_elevation_niche_1994_2024.csv"), index=False)

    # =========================================================================
    # PILLAR 3B: TALLA (2020) FLIGHT-POWER DENOMINATOR ARTIFACT & GENE EXPRESSION
    # =========================================================================
    tf = pd.read_csv(os.path.join(raw_dir, "talla_flight.csv")).dropna(subset=["Population", "Sex", "Area", "premass", "power", "time.min", "distance"]).copy()
    tf["is_east"] = (tf["Population"] == "east").astype(float)
    tf["is_male"] = (tf["Sex"] == "M").astype(float)
    tf["wing_loading"] = tf["premass"] / (tf["Area"] / 100.0)
    tf["log_power"] = np.log(tf["power"])

    # Exact formula audit: log(power) ~ log(premass) + log(averagevelocity) + log(time.sec)
    Xf = np.column_stack([np.ones(len(tf)), np.log(tf["premass"]), np.log(tf["averagevelocity"]), np.log(tf["time.sec"])])
    bf = np.linalg.lstsq(Xf, tf["log_power"].values, rcond=None)[0]
    pf_pred = Xf @ bf
    r2_formula = float(1.0 - np.sum((tf["log_power"].values - pf_pred) ** 2) / np.sum((tf["log_power"].values - tf["log_power"].mean()) ** 2))
    c_kin = 0.5 * tf["premass"] * (tf["averagevelocity"] ** 2) / tf["time.sec"]
    r_kin = float(np.corrcoef(tf["log_power"], np.log(c_kin))[0, 1])

    def ols_east(ycol, covs):
        X = np.column_stack([np.ones(len(tf))] + [tf[c].values for c in covs])
        y = tf[ycol].values
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        res = y - X @ b
        s2 = float(np.sum(res**2) / (len(y) - X.shape[1]))
        se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
        tv = float(b[1] / se[1])
        pv = float(2 * (1 - stats.t.cdf(abs(tv), len(y) - X.shape[1])))
        return {"beta_east": float(b[1]), "t": tv, "p": pv}

    talla_mw = {}
    for col in ["Area", "premass", "wing_loading", "time.min", "distance", "averagevelocity", "weightloss", "power"]:
        e_v = tf[tf["Population"] == "east"][col].values
        w_v = tf[tf["Population"] == "west"][col].values
        _, pv = stats.mannwhitneyu(e_v, w_v)
        talla_mw[col] = {"east_med": float(np.median(e_v)), "west_med": float(np.median(w_v)), "mw_p": float(pv)}

    te = pd.read_csv(os.path.join(raw_dir, "talla_expr.csv"))
    expr_res = {}
    raw_ps = []
    genes = sorted(te["Gene"].astype(str).unique())
    for g in genes:
        sub = te[te["Gene"].astype(str) == g]
        ev = sub[sub["Population"] == "east"]["LogRelexpr18S28S"].values
        wv = sub[sub["Population"] == "west"]["LogRelexpr18S28S"].values
        _, pmw = stats.mannwhitneyu(ev, wv)
        _, pt = stats.ttest_ind(ev, wv)
        raw_ps.append(pmw)
        expr_res[g] = {"east_mean": float(ev.mean()), "west_mean": float(wv.mean()), "mw_p": float(pmw), "t_p": float(pt)}
    # BH FDR
    order = np.argsort(raw_ps)
    fdr = np.empty(len(raw_ps))
    prev = 1.0
    for rank_idx in range(len(raw_ps) - 1, -1, -1):
        i = order[rank_idx]
        val = min(prev, raw_ps[i] * len(raw_ps) / (rank_idx + 1))
        fdr[i] = val
        prev = val
    for i, g in enumerate(genes):
        expr_res[g]["bh_fdr_mw"] = float(fdr[i])

    pillar3 = {
        "dem_elevations_m": dem_elevs,
        "empirical_winter_lapse_C_per_km": float(lapse_c_per_m * 1000.0),
        "merra2_grid_elev_m": e_hi,
        "mbbr_31yr_trends": mbbr_trends,
        "jan2002_positive_control_days": jan2002,
        "wet_freeze_winters_1994_2024": wf_winters,
        "talla_flight_formula_audit": {
            "exponents_const_m_v_t": [float(x) for x in bf],
            "R2_log_formula": r2_formula,
            "r_log_power_vs_05mv2_over_t": r_kin,
            "median_ratio_power_to_05mv2_over_t": float((tf["power"] / c_kin).median()),
        },
        "talla_flight_mw": talla_mw,
        "talla_flight_ols": {
            "Area_East_Sex": ols_east("Area", ["is_east", "is_male"]),
            "WingLoading_East_Sex": ols_east("wing_loading", ["is_east", "is_male"]),
            "Time_East_Sex": ols_east("time.min", ["is_east", "is_male"]),
            "Time_East_Sex_Area_Mass": ols_east("time.min", ["is_east", "is_male", "Area", "premass"]),
            "logPower_East_Sex": ols_east("log_power", ["is_east", "is_male"]),
            "logPower_East_Sex_Area_Mass": ols_east("log_power", ["is_east", "is_male", "Area", "premass"]),
            "logPower_East_Sex_Time": ols_east("log_power", ["is_east", "is_male", "time.min"]),
        },
        "talla_6genes_expression": expr_res,
    }

    summary = {
        "seed": SEED,
        "sources": sources,
        "total_downloaded_MB": float(sum(s["bytes"] for s in sources) / 1e6),
        "pillar1_spring_relay": {
            "jn_total_rows": int(len(jn)),
            "jn_ena_excl_sfl_rows": int(len(ena)),
            "piecewise_3seg_vs_linear": piecewise_res,
            "zone_slopes_2001_2020": zone_summary,
            "zone_paired_wilcoxon": zone_paired,
            "climate_driver_tests": driver_tests,
            "multivariate_G0_TX": mv_g0,
            "multivariate_G1_North": mv_g1,
            "observer_effort_audit_39_45N": {
                "n_1998": int(ns_vec[0]),
                "n_2020": int(ns_vec[-1]),
                "growth_factor": float(ns_vec[-1] / ns_vec[0]),
                "raw_min_d_per_dec": float(sl_raw_min.slope * 10.0),
                "raw_min_p": float(sl_raw_min.pvalue),
                "stationary_null_mean_d_per_dec": float(np.mean(null_sl)),
                "stationary_null_ci95": [float(np.percentile(null_sl, 2.5)), float(np.percentile(null_sl, 97.5))],
                "q50_adult_d_per_dec": float(sl_q50_ad.slope * 10.0),
                "q50_adult_p": float(sl_q50_ad.pvalue),
                "q50_milkweed_d_per_dec": float(sl_q50_mw.slope * 10.0),
                "q50_milkweed_p": float(sl_q50_mw.pvalue),
            },
            "ries_2007_2008_duplicate_audit": ries_audit,
        },
        "pillar2_geomagnetic_coldness": pillar2,
        "pillar3_mbbr_and_talla": pillar3,
    }
    with open(os.path.join(args.out_dir, "results_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    # =========================================================================
    # FIGURES (3 clean publication-grade multi-panel PNGs, ~180-230 KB each)
    # =========================================================================
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    # --- Figure 1: Spring Relay Bottleneck & Climate Drivers ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), dpi=150)

    # Panel A: 1-deg Latitude profile (Adult, Egg, Larva vs Milkweed)
    ax = axes[0]
    ax.axvspan(35.5, 40.0, color="#ffe5cc", alpha=0.55, label="G0->G1 Relay Pause (36-40°N)")
    ax.plot(prof["lat_bin"], prof["mw_q50"], "s-", color="#2b8cbe", lw=2.0, ms=4.5, label="Milkweed FIRST (smooth, 4.0 d/°)")
    ax.plot(prof["lat_bin"], prof["ad_q50"], "o-", color="#d95f02", lw=2.2, ms=5.0, label="Monarch Adult FIRST (3-seg p=6e-6)")
    ax.plot(prof["lat_bin"], prof["eg_q50"], "^--", color="#7570b3", lw=1.4, ms=4.0, alpha=0.85, label="Monarch Egg (3-seg p=2e-4)")
    ax.plot(prof["lat_bin"], prof["la_q50"], "v:", color="#e7298a", lw=1.4, ms=4.0, alpha=0.85, label="Monarch Larva (3-seg p=0.001)")
    ax.annotate("Relay stall:\n+7.4 d/°\n(15 km/d)", xy=(38, 118), xytext=(31.2, 134),
                arrowprops=dict(arrowstyle="->", color="#b30000", lw=1.2), fontsize=8, color="#b30000", fontweight="bold")
    ax.annotate("20-22 d\nmilkweed lead", xy=(41.5, 128), xytext=(41.2, 92),
                arrowprops=dict(arrowstyle="<->", color="#2b8cbe", lw=1.2), fontsize=8, color="#1b6388")
    ax.set_xlabel("Latitude Band (°N)")
    ax.set_ylabel("Median Arrival / Emergence (Day of Year)")
    ax.set_title("A. Multi-Generation Spring Relay (2001–2020)")
    ax.legend(fontsize=7.2, loc="upper left", frameon=False)
    ax.grid(alpha=0.25)

    # Panel B: Year-by-year 36-40N slope comparison (Paired controls)
    ax = axes[1]
    bdata = [
        zdf["ad_south"].dropna().values,
        zdf["ad_trans"].dropna().values,
        zdf["ad_north"].dropna().values,
        zdf["mw_trans"].dropna().values,
        zdf["pk_trans"].dropna().values,
    ]
    labels = ["Spring G0\n28–36°N", "Spring Relay\n36–40°N", "Spring G1\n40–45°N", "Milkweed\n36–40°N", "Fall 1-Gen\n40→36°N"]
    colors = ["#fdae6b", "#d95f02", "#fdae6b", "#2b8cbe", "#4daf4a"]
    bp = ax.boxplot(bdata, patch_artist=True, widths=0.52, medianprops=dict(color="black", lw=1.8))
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.8)
    ax.set_xticks(range(1, 6))
    ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel("Transit Slowness (Days per ° Latitude)")
    ax.set_title("B. 20-Yr Paired Zone & Single-Gen Controls")
    ax.annotate("p=0.008", xy=(1.5, 10.6), ha="center", fontsize=7.5)
    ax.annotate("p=0.0028 vs MW\np=0.00046 vs Fall", xy=(3.5, 11.2), ha="center", fontsize=7.5, color="#b30000", fontweight="bold")
    ax.set_ylim(0, 13.0)
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Physical Drivers LOYO CV R2 (Detrended + Controls)
    ax = axes[2]
    d_items = [
        ("G0 TX: Mar Temp", driver_tests["G0_TX_vs_MarT"]["loyo_r2"], "#d95f02"),
        ("G0 TX: Mar LLJ V50", driver_tests["G0_TX_vs_MarV50"]["loyo_r2"], "#fc8d62"),
        ("G1 Nor: Mar–May Temp", driver_tests["G1_Nor_vs_CorridorT"]["loyo_r2"], "#d95f02"),
        ("G1 Nor: Dynamic GDD", driver_tests["G1_Nor_vs_GDD_dynamic"]["loyo_r2"], "#e6ab02"),
        ("G1 Nor: Fixed GDD", driver_tests["G1_Nor_vs_GDD_fixed"]["loyo_r2"], "#b3b3b3"),
        ("G1 Nor: Apr–May LLJ", driver_tests["G1_Nor_vs_MidAprMayV50"]["loyo_r2"], "#b3b3b3"),
        ("Milkweed: Mar–May T", driver_tests["MW_Nor_vs_CorridorT"]["loyo_r2"], "#2b8cbe"),
        ("CTL: G1 vs Oct–Nov T", driver_tests["CTL_G1_Nor_vs_OctNovT"]["loyo_r2"], "#636363"),
    ]
    y_pos = np.arange(len(d_items))
    vals = [x[1] for x in d_items]
    cols_c = [x[2] for x in d_items]
    ax.barh(y_pos, vals, color=cols_c, alpha=0.88, edgecolor="black", linewidth=0.5)
    ax.axvline(0, color="black", lw=1.0)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([x[0] for x in d_items], fontsize=7.8)
    ax.invert_yaxis()
    ax.set_xlabel("Detrended Leave-One-Year-Out CV R²")
    ax.set_title("C. Spring Relay Drivers & Off-Season Controls")
    ax.set_xlim(-0.22, 0.45)
    for i, v in enumerate(vals):
        ax.text(v + (0.012 if v >= 0 else -0.012), i, f"{v:+.2f}", va="center", ha="left" if v >= 0 else "right", fontsize=7.5)
    ax.grid(axis="x", alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "fig1_spring_relay_bottleneck_and_drivers.png"), dpi=150)
    plt.close(fig)

    # --- Figure 2: Shively-Moore Geomagnetic Map Falsification & Coldness Audit ---
    fig = plt.figure(figsize=(14.5, 4.5), dpi=150)

    # Panel A: Polar plot of 3DS, OWS, 3DN (n=23 repeated measures)
    ax1 = fig.add_subplot(1, 3, 1, projection="polar")
    # Note coordinate system: North=90 deg, South=270 deg, 0 deg = East/Right in standard math polar!
    for col, lbl, c, rad in [
        ("a_3DS", "3DS (South 3°, μ=348°, R=0.81)", "#1b9e77", 0.84),
        ("a_OWS", "@OWS (Sanctuary, μ=355°, R=0.88)", "#7570b3", 0.92),
        ("a_3DN", "3DN (North 3°, μ=345°, R=0.94)", "#d95f02", 1.00),
    ]:
        ang = np.deg2rad(rm[col].values)
        ax1.scatter(ang, np.full_like(ang, rad), s=22, color=c, alpha=0.75, label=lbl)
        st = rm_stats[col]
        mu_r = np.deg2rad(st["mean_deg"])
        ax1.annotate("", xy=(mu_r, st["R"]), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=c, lw=2.2))
    ax1.set_thetagrids([0, 90, 180, 270], ["0°", "Mag N\n(90°)", "180°", "Mag S\n(270°)"])
    ax1.set_ylim(0, 1.12)
    ax1.set_yticks([0.5, 1.0])
    ax1.set_yticklabels(["0.5", "1.0"], fontsize=7)
    ax1.set_title("A. Map-Sense Falsified (n=23 RM)\nHotelling p = 0.14–0.56", pad=12, fontsize=9.5)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.37), fontsize=7.2, frameon=False)

    # Panel B: Coldness (n=10) vs Fall (n=4) post-3DN polar plot
    ax2 = fig.add_subplot(1, 3, 2, projection="polar")
    ax2.scatter(np.deg2rad(pre_cold), np.full_like(pre_cold, 0.82), s=25, color="#969696", alpha=0.7, label="Cold Pre-3DN (μ=346°, R=0.97)")
    ax2.scatter(np.deg2rad(post_cold), np.full_like(post_cold, 0.96), s=38, color="#2b8cbe", edgecolor="black", lw=0.5, label="Cold Post (n=10, μ=15°, R=0.76)")
    ax2.scatter(np.deg2rad(post_fall), np.full_like(post_fall, 1.06), s=42, marker="s", color="#e31a1c", edgecolor="black", lw=0.5, label="Fall CTL Post (n=4, μ=342°, R=0.96)")
    for st, c in [(pillar2["cold_n10"]["pre"], "#737373"), (pillar2["cold_n10"]["post"], "#2b8cbe"), (pillar2["fall_n4"]["post"], "#e31a1c")]:
        ax2.annotate("", xy=(np.deg2rad(st["mean_deg"]), st["R"]), xytext=(0, 0), arrowprops=dict(arrowstyle="->", color=c, lw=2.3))
    ax2.set_thetagrids([0, 90, 180, 270], ["0°", "Mag N\n(90°)", "180°", "Mag S\n(270°)"])
    ax2.set_ylim(0, 1.16)
    ax2.set_yticks([0.5, 1.0])
    ax2.set_yticklabels(["0.5", "1.0"], fontsize=7)
    ax2.set_title("B. Cold Recalibration Split (+29°)\nV-test vs 90°N: p=0.184", pad=12, fontsize=9.5)
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, -0.37), fontsize=7.2, frameon=False)

    # Panel C: Survival Natural Experiment & Statistical Boundary Bar
    ax3 = fig.add_subplot(1, 3, 3)
    cats = ["Coldness\nSurvival\n(10/12)", "Fall Control\nSurvival\n(4/11)"]
    rates = [100 * n_w_surv / n_w_tot, 100 * n_f_surv / n_f_tot]
    bars = ax3.bar([0, 1], rates, width=0.5, color=["#2b8cbe", "#e31a1c"], alpha=0.85, edgecolor="black")
    for b, r_val in zip(bars, rates):
        ax3.text(b.get_x() + b.get_width() / 2, r_val + 2.5, f"{r_val:.1f}%", ha="center", fontweight="bold", fontsize=9)
    ax3.set_xticks([0, 1])
    ax3.set_xticklabels(cats, fontsize=8.5)
    ax3.set_ylim(0, 108)
    ax3.set_ylabel("24-Day Survival to Post-Test (%)")
    ax3.set_title("C. Cold Survival Benefit & Audit Bounds")
    ax3.text(
        0.97, 0.96,
        f"Survival Fisher OR = {or_surv:.2f}\n(p = {p_surv:.4f})\n\n"
        f"Recalibration Audit:\n"
        f"• Hotelling (Cold): p = 0.0031\n"
        f"• Sign-perm (Cold): p = 0.091\n"
        f"• Group perm (10v4): p = 0.159\n"
        f"• V-test vs 90°N: p = 0.184",
        transform=ax3.transAxes, fontsize=7.3, va="top", ha="right",
        bbox=dict(boxstyle="round,pad=0.38", facecolor="#f7f7f7", edgecolor="#cccccc"),
    )
    ax3.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.subplots_adjust(bottom=0.25)
    plt.savefig(os.path.join(args.out_dir, "fig2_geomagnetic_compass_cold_audit.png"), dpi=150)
    plt.close(fig)

    # --- Figure 3: MBBR Elevation Microclimate & Talla Flight-Power Artifact ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), dpi=150)

    # Panel A: MBBR 31-winter Tmin/Tmean warming vs Summer rainy season
    ax = axes[0]
    ax.plot(w_yr["wseason"], w_yr["Tmean"], "o-", color="#d95f02", lw=1.6, ms=4, label=f"Winter Tmean (+{mbbr_trends['winter_NovMar']['Tmean']['slope_C_per_dec']:.2f}°C/dec, p=8e-4)")
    ax.plot(w_yr["wseason"], w_yr["Tmin"], "s-", color="#2b8cbe", lw=1.6, ms=4, label=f"Winter Tmin (+{mbbr_trends['winter_NovMar']['Tmin']['slope_C_per_dec']:.2f}°C/dec, p=1.5e-4)")
    # Trend lines
    for ycol, c in [("Tmean", "#d95f02"), ("Tmin", "#2b8cbe")]:
        z = np.polyfit(w_yr["wseason"], w_yr[ycol], 1)
        ax.plot(w_yr["wseason"], np.polyval(z, w_yr["wseason"]), "--", color=c, lw=1.2)
    # Mark the 3 wet-freeze disaster winters
    for yr_wf in [1995, 2001, 2009]:
        yv = w_yr.loc[w_yr["wseason"] == yr_wf, "Tmin"].values[0]
        ax.scatter([yr_wf], [yv], s=85, facecolors="none", edgecolors="#b30000", lw=1.8, zorder=5)
    ax.annotate("3/3 Wet-Freeze Disasters\n(1995–96, 2001–02, 2009–10)", xy=(2001, w_yr.loc[w_yr["wseason"] == 2001, "Tmin"].values[0]),
                xytext=(1998, -1.6), arrowprops=dict(arrowstyle="->", color="#b30000", lw=1.1), fontsize=7.6, color="#b30000", fontweight="bold")
    ax.set_xlabel("Overwintering Season Start Year (Nov–Mar)")
    ax.set_ylabel("El Rosario (3,171 m) Temperature (°C)")
    ax.set_title("A. MBBR 31-Winter Warming (1.8× Summer)")
    ax.set_ylim(-2.5, 11.2)
    ax.legend(fontsize=7.1, loc="upper left", frameon=False)
    ax.grid(alpha=0.25)

    # Panel B: Dual Thermal Elevation Niche (2400-3700 m)
    ax = axes[1]
    ax.axvspan(3000, 3300, color="#d9f0d3", alpha=0.65, label="Real Oyamel Sanctuary Band")
    ax.plot(eldf["elev_m"], eldf["early_1994_2008_freeze_m4_d"], "o--", color="#2166ac", lw=1.5, ms=4, label="Freeze <=-4°C d/yr (1994–08)")
    ax.plot(eldf["elev_m"], eldf["recent_2010_2024_freeze_m4_d"], "o-", color="#67a9cf", lw=1.8, ms=4, label="Freeze <=-4°C d/yr (2010–24)")
    ax.set_xlabel("Elevation (m, Trans-Mexican Volcanic Belt)")
    ax.set_ylabel("Severe Freeze Days / Winter (Tmin <= -4°C)", color="#2166ac")
    ax.tick_params(axis="y", labelcolor="#2166ac")
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(eldf["elev_m"], eldf["early_1994_2008_warm_18C_d"], "s--", color="#b2182b", lw=1.5, ms=4, label="Warm >=18°C d/yr (1994–08)")
    ax2.plot(eldf["elev_m"], eldf["recent_2010_2024_warm_18C_d"], "s-", color="#ef8a62", lw=1.8, ms=4, label="Warm >=18°C d/yr (2010–24)")
    ax2.set_ylabel("Warm Flight / Lipid-Burn Days (Tmax >= 18°C)", color="#b2182b")
    ax2.tick_params(axis="y", labelcolor="#b2182b")
    ax.set_title("B. Dual Thermal Bounds (+63–72 m/dec Shift)")
    lines1, labs1 = ax.get_legend_handles_labels()
    lines2, labs2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labs1 + labs2, fontsize=6.5, loc="upper center", frameon=True, facecolor="white", framealpha=0.85)
    ax.grid(alpha=0.25)

    # Panel C: Talla (2020) Flight Power Denominator Artifact
    ax = axes[2]
    for pop, c, mk, lbl in [("east", "#d95f02", "o", "East (n=27, med 13.7 min)"), ("west", "#2b8cbe", "s", "West (n=29, med 8.4 min)")]:
        sub = tf[tf["Population"] == pop]
        ax.scatter(sub["time.min"], sub["power"] * 1e4, color=c, marker=mk, s=34, alpha=0.85, edgecolor="black", lw=0.4, label=lbl)
    # Theoretical 1/t curve at median mass & velocity
    t_grid = np.linspace(1.8, 31, 100)
    m_med = tf["premass"].median()
    v_med = tf["averagevelocity"].median()
    p_curve = 0.5 * m_med * (v_med**2) / (t_grid * 60.0) * 1e4
    ax.plot(t_grid, p_curve, "k--", lw=1.5, label=r"$\frac{1}{2}mv^2 / t_{\mathrm{total}}$ ($R^2$=0.997)")
    ax.set_xlabel("Total Flight Duration (minutes)")
    ax.set_ylabel("Reported `power` (×10⁻⁴)")
    ax.set_title("C. Talla (2020) Power Denominator Artifact")
    ax.set_yscale("log")
    ax.legend(fontsize=7.2, loc="upper right", frameon=False)
    ax.text(
        0.04, 0.08,
        "Naive East vs West: p = 0.028\nCtrl Flight Time: p = 0.378 (Null)\nMass-loss/dist: p = 0.987 (Null)",
        transform=ax.transAxes, fontsize=7.5,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f7f7f7", edgecolor="#cccccc"),
    )
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "fig3_mbbr_microclimate_and_talla_flight.png"), dpi=150)
    plt.close(fig)

    print("SUCCESS: All analyses, CSVs, JSON, and 3 figures generated.")
    print(f"Total canonical source size: {summary['total_downloaded_MB']:.2f} MB")
    print("Key G1 North (5-st) CorridorT:", driver_tests["G1_Nor_vs_CorridorT"])
    print("Key G0 TX (5-st) MarT:", driver_tests["G0_TX_vs_MarT"], "MarV50:", driver_tests["G0_TX_vs_MarV50"])
    print("Multivariate G0:", mv_g0)
    print("Multivariate G1:", mv_g1)


if __name__ == "__main__":
    main()
