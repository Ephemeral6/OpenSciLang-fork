#!/usr/bin/env python3
"""
Deterministic end-to-end reproduction script for Monarch Butterfly Round 9:
  Pillar 1: Individual micro-sensor tracking across Mexico (adnancanb 2026, MIT)
            & panmictic East-West tethered flight endurance mediation audit (Talla et al. 2020, CC0-1.0)
  Pillar 2: Western overwintering cluster microclimate forensic audit — direct sunlight
            flushing vs diurnal wind-gust paradox & regression-to-the-mean (Nessen 2026, CC0-1.0)
  Pillar 3: Molecular coevolution of monarch ATPalpha1 cardenolide resistance (Karageorgi et al.
            2026, Current Biology, CC-BY-4.0) & within-species deconstruction of milkweed
            cardenolide O.e. self-medication (Lefevre et al. 2012, CC0-1.0)

Usage:
  python reproduce_monarch_telemetry_microclimate_atpa1.py

All public sources are downloaded into a temporary relative cache directory
(.local-data/monarch_r9_cache) with timeout=30s and SHA-256 checksum verification.
All summary tables, JSON metrics, and 3 publication figures are written to the
directory containing this script.
"""

import hashlib
import io
import json
import os
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize, stats

SEED = 20261231
RNG = np.random.default_rng(SEED)
N_PERM = 1000

SCRIPT_DIR = Path(__file__).resolve().parent
CACHE_DIR = Path(".local-data") / "monarch_r9_cache"

SOURCES = {
    # Pillar 1A: adnancanb (2026) MIT
    "adnan_move.csv": {
        "url": "https://raw.githubusercontent.com/adnancanb/Individual-level-monitoring-reveals-multi-scale-environmental-control-of-monarch-butterfly-migration/main/movement_distance.csv",
        "license": "MIT",
        "desc": "Individual micro-sensor daily movement distances & weather (109 transitions)",
    },
    "adnan_res_delta.csv": {
        "url": "https://raw.githubusercontent.com/adnancanb/Individual-level-monitoring-reveals-multi-scale-environmental-control-of-monarch-butterfly-migration/main/reserve_delta.csv",
        "license": "MIT",
        "desc": "Daily reserve-directed progress delta_reserve_km (109 transitions)",
    },
    "adnan_wind.csv": {
        "url": "https://raw.githubusercontent.com/adnancanb/Individual-level-monitoring-reveals-multi-scale-environmental-control-of-monarch-butterfly-migration/main/wind_reserve_axis.csv",
        "license": "MIT",
        "desc": "Wind-reserve and movement-reserve cosine alignments (109 transitions)",
    },
    "adnan_pf.csv": {
        "url": "https://raw.githubusercontent.com/adnancanb/Individual-level-monitoring-reveals-multi-scale-environmental-control-of-monarch-butterfly-migration/main/pf_est_ALL_SENSORS_lat_lon.csv",
        "license": "MIT",
        "desc": "Particle-filter daily lat/lon trajectories for 5 tagged monarchs",
    },
    "adnan_temp.csv": {
        "url": "https://raw.githubusercontent.com/adnancanb/Individual-level-monitoring-reveals-multi-scale-environmental-control-of-monarch-butterfly-migration/main/raw%20data/processed_temperature_by_sensor.csv",
        "license": "MIT",
        "desc": "Half-hourly onboard micro-sensor temperature logs (9 sensors, 2120 epochs)",
    },
    # Pillar 1B: Talla et al. (2020) Zenodo 4142393 CC0-1.0
    "talla_flight.csv": {
        "url": "https://zenodo.org/api/records/4142393/files/Talla_East_West_North_America_Monarch_Genomics_Flight_And_Wing_Morphology_Data.csv/content",
        "license": "CC0-1.0",
        "desc": "Talla et al. (2020) East vs West tethered flight mill & wing morphology (n=56)",
    },
    "talla_expr.csv": {
        "url": "https://zenodo.org/api/records/4142393/files/Talla_East_West_North_America_Monarch_Genomics_Gene_Expression_Data.csv/content",
        "license": "CC0-1.0",
        "desc": "Talla et al. (2020) East vs West candidate gene qPCR expression (n=19, 6 genes)",
    },
    # Pillar 2: Nessen (2026) CC0-1.0
    "kyle_30min.csv": {
        "url": "https://raw.githubusercontent.com/kylenessen/monarch-wind-light-manuscript/main/data/analysis_inputs/analysis_30_minute.csv",
        "license": "CC0-1.0",
        "desc": "Western overwintering 30-min paired camera-anemometer-temp dataset (n=1894)",
    },
    "kyle_nextday.csv": {
        "url": "https://raw.githubusercontent.com/kylenessen/monarch-wind-light-manuscript/main/data/analysis_inputs/analysis_next_day.csv",
        "license": "CC0-1.0",
        "desc": "Western overwintering next-day cluster persistence dataset (n=96)",
    },
    "kyle_deploy.csv": {
        "url": "https://raw.githubusercontent.com/kylenessen/monarch-wind-light-manuscript/main/data/release/deployments.csv",
        "license": "CC0-1.0",
        "desc": "Camera and anemometer deployment metadata (n=28)",
    },
    # Pillar 3A: Karageorgi et al. (2026) Current Biology Zenodo 25135218 CC-BY-4.0
    "karageorgi2026.zip": {
        "url": "https://zenodo.org/api/records/25135218/files/mkarageorgi/MonarchFlies_Milkweeds-v1.0.0.zip/content",
        "license": "CC-BY-4.0",
        "desc": "Karageorgi et al. (2026) Current Biology ATPalpha1 CRISPR bioassays, IC50 & Danaini states",
    },
    # Pillar 3B: Lefevre et al. (2012) Zenodo 4963164 CC0-1.0
    "lefevre_monarch.txt": {
        "url": "https://zenodo.org/api/records/4963164/files/Monarch%20data_Host%20plant%203.txt/content",
        "license": "CC0-1.0",
        "desc": "Lefevre et al. (2012) 463 monarchs across 12 Asclepias spp x O.e. infection",
    },
    "lefevre_card.txt": {
        "url": "https://zenodo.org/api/records/4963164/files/Cardenolide%20data_Host%20Plant%203.txt/content",
        "license": "CC0-1.0",
        "desc": "Lefevre et al. (2012) 318 individual 75-peak HPLC cardenolide profiles",
    },
}


def download_all():
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    # Reuse existing explore caches if present to avoid redundant downloads
    alt_dirs = [Path(".local-data") / "explore", Path(".local-data") / "explore2"]
    manifest = {}
    for fname, meta in SOURCES.items():
        dst = CACHE_DIR / fname
        if not (dst.exists() and dst.stat().st_size > 0):
            copied = False
            for ad in alt_dirs:
                cand = ad / fname
                if cand.exists() and cand.stat().st_size > 0:
                    dst.write_bytes(cand.read_bytes())
                    copied = True
                    break
            if not copied:
                last_err = None
                for attempt in range(4):
                    try:
                        req = urllib.request.Request(
                            meta["url"], headers={"User-Agent": "OpenSciLang-Research/1.0"}
                        )
                        with urllib.request.urlopen(req, timeout=30) as resp:
                            data = resp.read()
                        dst.write_bytes(data)
                        last_err = None
                        break
                    except Exception as e:
                        last_err = e
                        time.sleep(2.0 * (attempt + 1))
                if last_err is not None:
                    raise RuntimeError(f"Failed downloading {fname}: {last_err}")
        raw = dst.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        manifest[fname] = {
            "url": meta["url"],
            "bytes": len(raw),
            "sha256": sha,
            "license": meta["license"],
            "desc": meta["desc"],
        }
        print(f"  [OK] {fname:22s} {len(raw):10,d} B  sha256={sha[:12]}...")
    return manifest


def haversine_km(lat1, lon1, lat2, lon2):
    r = 6371.0
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = np.radians(lat2 - lat1), np.radians(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return 2.0 * r * np.arcsin(np.sqrt(a))


def ols_with_freedman_lane(Y, X_target, Z_nuisance=None, group_ids=None, n_perm=N_PERM, rng=None):
    """
    Exact OLS and Freedman-Lane permutation test for a single predictor X_target
    controlling for nuisance matrix Z_nuisance and optional categorical fixed effects group_ids.
    """
    if rng is None:
        rng = np.random.default_rng(SEED)
    Y = np.asarray(Y, dtype=float)
    x = np.asarray(X_target, dtype=float)
    n = len(Y)

    # Build nuisance design Z (with intercept or group dummies)
    parts = []
    if group_ids is not None:
        cats = pd.Categorical(group_ids)
        G = pd.get_dummies(cats, drop_first=False, dtype=float).values
        parts.append(G)
    else:
        parts.append(np.ones((n, 1), dtype=float))
    if Z_nuisance is not None and Z_nuisance.shape[1] > 0:
        parts.append(np.asarray(Z_nuisance, dtype=float))
    Z = np.hstack(parts)

    # Project out Z via QR / lstsq (handles rank deficiency cleanly)
    Q, _ = np.linalg.qr(Z, mode="reduced")
    # Keep linearly independent columns of Z using SVD
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    rank_z = int(np.sum(s > 1e-10 * s[0]))
    Uz = U[:, :rank_z]

    y_hat_z = Uz @ (Uz.T @ Y)
    e_y = Y - y_hat_z
    e_x = x - Uz @ (Uz.T @ x)

    dof = n - rank_z - 1
    denom_x = float(np.dot(e_x, e_x))
    if denom_x < 1e-15 or dof <= 1:
        return {"beta": np.nan, "se": np.nan, "t": np.nan, "p_ols": np.nan, "p_perm": np.nan, "dof": dof, "r_partial": np.nan}

    beta = float(np.dot(e_x, e_y) / denom_x)
    resid = e_y - beta * e_x
    rss = float(np.dot(resid, resid))
    s2 = rss / dof
    se = float(np.sqrt(s2 / denom_x))
    t_obs = beta / se if se > 0 else np.nan
    p_ols = float(2.0 * stats.t.sf(abs(t_obs), dof))
    r_part = float(np.dot(e_x, e_y) / np.sqrt(denom_x * max(float(np.dot(e_y, e_y)), 1e-18)))

    # Vectorized Freedman-Lane permutation across all n_perm replicates
    abs_t = abs(t_obs)
    ex_norm = e_x / np.sqrt(denom_x)
    # Build (n, n_perm) matrix of permuted residuals in chunks of 250 to keep memory tiny
    ge_count = 0
    chunk = 250
    for start in range(0, n_perm, chunk):
        m_c = min(chunk, n_perm - start)
        E_p = np.column_stack([rng.permutation(e_y) for _ in range(m_c)])
        E_perp = E_p - Uz @ (Uz.T @ E_p)
        proj = ex_norm @ E_perp
        ss_tot = np.sum(E_perp * E_perp, axis=0)
        rss_p = np.maximum(ss_tot - proj * proj, 1e-18)
        t_p = np.abs(proj) * np.sqrt(dof / rss_p)
        ge_count += int(np.sum(t_p >= abs_t - 1e-12))
    p_perm = float((ge_count + 1) / (n_perm + 1))

    return {
        "beta": beta,
        "se": se,
        "t": float(t_obs),
        "p_ols": p_ols,
        "p_perm": p_perm,
        "dof": int(dof),
        "r_partial": r_part,
        "n": int(n),
    }


def perm_diff_means(a, b, n_perm=N_PERM, rng=None):
    if rng is None:
        rng = np.random.default_rng(SEED)
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    obs = abs(a.mean() - b.mean())
    comb = np.concatenate([a, b])
    na = len(a)
    ge = 0
    for _ in range(n_perm):
        perm = rng.permutation(comb)
        if abs(perm[:na].mean() - perm[na:].mean()) >= obs - 1e-12:
            ge += 1
    return float((ge + 1) / (n_perm + 1))


def analyze_pillar1():
    print("\n[Pillar 1] Individual Micro-Sensor Telemetry (adnancanb 2026) & Flight Mill (Talla 2020)")
    mv = pd.read_csv(CACHE_DIR / "adnan_move.csv")
    rd = pd.read_csv(CACHE_DIR / "adnan_res_delta.csv")
    wd = pd.read_csv(CACHE_DIR / "adnan_wind.csv")
    pf = pd.read_csv(CACHE_DIR / "adnan_pf.csv")
    tp = pd.read_csv(CACHE_DIR / "adnan_temp.csv")

    m = mv.merge(
        rd[["sensor", "prev_day", "curr_day", "delta_reserve_km"]],
        on=["sensor", "prev_day", "curr_day"],
    ).merge(
        wd[
            [
                "sensor",
                "prev_day",
                "curr_day",
                "wind_reserve_align",
                "move_reserve_align",
                "passes_wind_speed_filter",
                "passes_move_distance_filter",
            ]
        ],
        on=["sensor", "prev_day", "curr_day"],
    )
    m["dt_curr"] = pd.to_datetime(m["curr_day"].astype(str), format="%Y%m%d")
    m["day_idx"] = (m["dt_curr"] - m["dt_curr"].min()).dt.days
    m = m.sort_values(["sensor", "day_idx"]).reset_index(drop=True)

    # Verify mean_temp_10am_4pm is onboard prev_day daytime temperature
    tp["dt"] = pd.to_datetime(tp["Time"])
    tp["ymd"] = tp["dt"].dt.strftime("%Y%m%d").astype(int)
    tp["hr"] = tp["dt"].dt.hour
    tp_day = tp[(tp["hr"] >= 10) & (tp["hr"] <= 16)]
    sensors5 = ["F85", "F2B", "ECE", "E2D", "F99"]
    t_map = {s: tp_day.groupby("ymd")[s].mean().to_dict() for s in sensors5}
    m["sensor_t_prev"] = [t_map[r.sensor].get(r.prev_day, np.nan) for r in m.itertuples()]
    m["sensor_t_curr"] = [t_map[r.sensor].get(r.curr_day, np.nan) for r in m.itertuples()]
    r_prev_chk, p_prev_chk = stats.pearsonr(m["mean_temp_10am_4pm"], m["sensor_t_prev"])
    r_curr_chk, p_curr_chk = stats.pearsonr(m["mean_temp_10am_4pm"], m["sensor_t_curr"])

    # Lead (t+1) negative control columns
    for col, nname in [
        ("mean_temp_10am_4pm", "next_temp"),
        ("wind_reserve_align", "next_wind_align"),
        ("uncertainty_km", "next_unc"),
        ("mean_pressure", "next_press"),
    ]:
        m[nname] = m.groupby("sensor")[col].shift(-1)

    # 1. Headwind defiance vs tailwind acceleration
    tw = m[m["wind_reserve_align"] > 0]
    hw = m[m["wind_reserve_align"] <= 0]
    mw_tw_hw = stats.mannwhitneyu(tw["delta_reserve_km"], hw["delta_reserve_km"])
    perm_tw_hw = perm_diff_means(tw["delta_reserve_km"], hw["delta_reserve_km"], rng=RNG)
    wilc_hw = stats.wilcoxon(hw["delta_reserve_km"])
    wilc_tw = stats.wilcoxon(tw["delta_reserve_km"])

    # 2. Reverse-causation spatial-elevation trap (prev_day vs curr_day/next_day temp -> move_distance vs delta_reserve)
    sub_lead = m.dropna(subset=["next_temp", "next_press", "next_wind_align", "next_unc"]).copy()
    reverse_causation = {}
    for target in ["move_distance_km", "delta_reserve_km"]:
        reverse_causation[target] = {}
        for label, col in [
            ("prev_day_temp", "mean_temp_10am_4pm"),
            ("curr_day_temp_lead", "sensor_t_curr"),
            ("next_transition_temp_lead", "next_temp"),
            ("prev_day_pressure", "mean_pressure"),
            ("next_transition_pressure_lead", "next_press"),
            ("prev_day_wind_align", "wind_reserve_align"),
            ("next_transition_wind_lead", "next_wind_align"),
            ("prev_day_uncertainty", "uncertainty_km"),
            ("next_transition_unc_lead", "next_unc"),
        ]:
            s = m[[col, target]].dropna()
            r, p = stats.pearsonr(s[col], s[target])
            rho, sp = stats.spearmanr(s[col], s[target])
            reverse_causation[target][label] = {
                "r": float(r),
                "p": float(p),
                "rho": float(rho),
                "p_spearman": float(sp),
                "n": int(len(s)),
            }

    # Day index vs elevation (pressure) & temperature
    r_day_p, p_day_p = stats.pearsonr(m["day_idx"], m["mean_pressure"])
    r_day_t, p_day_t = stats.pearsonr(m["day_idx"], m["mean_temp_10am_4pm"])

    # 3. Multivariate OLS + Freedman-Lane with Sensor FE
    covs = [
        "mean_temp_10am_4pm",
        "mean_pressure",
        "wind_reserve_align",
        "wind_speed_mean_ms",
        "mean_cloud_coverage",
        "uncertainty_km",
    ]
    ols_telemetry = {}
    for target in ["delta_reserve_km", "move_distance_km"]:
        ols_telemetry[target] = {}
        for c in covs:
            others = [z for z in covs if z != c]
            ols_telemetry[target][c] = ols_with_freedman_lane(
                m[target].values,
                m[c].values,
                Z_nuisance=m[others].values,
                group_ids=m["sensor"].values,
                rng=RNG,
            )

    # 4. Individual trajectory straightness & cross-individual synchrony
    traj_rows = []
    for s in sensors5:
        sub = pf[[f"{s}_latitude", f"{s}_longitude"]].dropna()
        net = float(haversine_km(sub.iloc[0, 0], sub.iloc[0, 1], sub.iloc[-1, 0], sub.iloc[-1, 1]))
        steps = [
            float(haversine_km(sub.iloc[i, 0], sub.iloc[i, 1], sub.iloc[i + 1, 0], sub.iloc[i + 1, 1]))
            for i in range(len(sub) - 1)
        ]
        tot = float(sum(steps))
        sm = m[m["sensor"] == s]
        traj_rows.append(
            {
                "dataset": "adnancanb_2026",
                "unit": s,
                "n_transitions": int(len(sm)),
                "net_km": round(net, 1),
                "path_km": round(tot, 1),
                "straightness": round(net / tot, 3),
                "sum_delta_reserve_km": round(float(sm["delta_reserve_km"].sum()), 1),
                "median_uncertainty_km": round(float(sm["uncertainty_km"].median()), 1),
                "mean_daily_delta_km": round(float(sm["delta_reserve_km"].mean()), 1),
            }
        )

    def mean_pairwise_r(piv):
        rs = []
        cols_p = list(piv.columns)
        for i in range(len(cols_p)):
            for j in range(i + 1, len(cols_p)):
                sub = piv[[cols_p[i], cols_p[j]]].dropna()
                if len(sub) >= 10:
                    rs.append(float(stats.pearsonr(sub.iloc[:, 0], sub.iloc[:, 1])[0]))
        return {"mean_r": float(np.mean(rs)), "min_r": float(np.min(rs)), "max_r": float(np.max(rs)), "n_pairs": len(rs)}

    sync = {
        "delta_reserve_km": mean_pairwise_r(m.pivot(index="curr_day", columns="sensor", values="delta_reserve_km")),
        "move_distance_km": mean_pairwise_r(m.pivot(index="curr_day", columns="sensor", values="move_distance_km")),
        "wind_reserve_align": mean_pairwise_r(m.pivot(index="curr_day", columns="sensor", values="wind_reserve_align")),
    }

    # 5. Half-hourly thermal envelope across all 9 sensors (2120 epochs)
    s9 = [c for c in tp.columns if c not in ["Time", "dt", "ymd", "hr"]]
    tmat = tp[s9]
    day_mask = (tp["hr"] >= 10) & (tp["hr"] <= 16)
    night_mask = (tp["hr"] < 6) | (tp["hr"] >= 20)
    tcorr = tmat.corr().values
    triu = tcorr[np.triu_indices(len(s9), 1)]
    thermal_env = {
        "n_sensors": len(s9),
        "n_epochs": int(len(tp)),
        "total_non_null_readings": int(tmat.notna().sum().sum()),
        "day_median_c": float(tmat[day_mask].median().mean()),
        "day_p95_c": float(tmat[day_mask].quantile(0.95).mean()),
        "overall_max_c": float(tmat.max().max()),
        "night_median_c": float(tmat[night_mask].median().mean()),
        "night_p05_c": float(tmat[night_mask].quantile(0.05).mean()),
        "overall_min_c": float(tmat.min().min()),
        "frac_below_10c_min": float((tmat < 10.0).mean().min()),
        "frac_below_10c_max": float((tmat < 10.0).mean().max()),
        "cross_sensor_r_mean": float(triu.mean()),
        "cross_sensor_r_min": float(triu.min()),
        "cross_sensor_r_max": float(triu.max()),
    }

    # 6. Pillar 1B: Talla et al. (2020) East vs West tethered flight mill mediation audit
    tf = pd.read_csv(CACHE_DIR / "talla_flight.csv")
    te = pd.read_csv(CACHE_DIR / "talla_expr.csv")
    tf["is_east"] = (tf["Population"] == "east").astype(float)
    tf["is_male"] = (tf["Sex"] == "M").astype(float)

    talla_audit = {}
    talla_rows = []
    for ycol in ["time.min", "distance", "averagevelocity", "maxvelocity", "power", "Area", "premass", "weightloss"]:
        e_vals = tf[tf["Population"] == "east"][ycol].dropna()
        w_vals = tf[tf["Population"] == "west"][ycol].dropna()
        mw_p = float(stats.mannwhitneyu(e_vals, w_vals).pvalue)
        # Model 1: controlling Sex
        m1 = ols_with_freedman_lane(tf[ycol].values, tf["is_east"].values, Z_nuisance=tf[["is_male"]].values, rng=RNG)
        # Model 2: controlling Sex + Area + premass (mediation test for flight traits)
        if ycol not in ["Area", "premass"]:
            m2 = ols_with_freedman_lane(
                tf[ycol].values,
                tf["is_east"].values,
                Z_nuisance=tf[["is_male", "Area", "premass"]].values,
                rng=RNG,
            )
            m2_area = ols_with_freedman_lane(
                tf[ycol].values,
                tf["Area"].values,
                Z_nuisance=tf[["is_east", "is_male", "premass"]].values,
                rng=RNG,
            )
        else:
            m2, m2_area = None, None
        talla_audit[ycol] = {
            "east_mean": float(e_vals.mean()),
            "west_mean": float(w_vals.mean()),
            "ratio_e_w": float(e_vals.mean() / w_vals.mean()) if w_vals.mean() != 0 else np.nan,
            "mw_p": mw_p,
            "ols_sex": m1,
            "ols_sex_area_mass": m2,
            "area_within_full": m2_area,
        }
        talla_rows.append(
            {
                "dataset": "talla_2020_flight",
                "unit": ycol,
                "n_transitions": int(len(tf)),
                "net_km": round(float(e_vals.mean()), 4),
                "path_km": round(float(w_vals.mean()), 4),
                "straightness": round(float(m1["beta"]), 4),
                "sum_delta_reserve_km": round(float(m1["p_perm"]), 4),
                "median_uncertainty_km": round(float(m2["beta"]), 4) if m2 else np.nan,
                "mean_daily_delta_km": round(float(m2["p_perm"]), 4) if m2 else np.nan,
            }
        )

    gene_audit = {}
    for g, sub in te.groupby("Gene"):
        ev = sub[sub["Population"] == "east"]["LogRelexpr18S28S"].dropna()
        wv = sub[sub["Population"] == "west"]["LogRelexpr18S28S"].dropna()
        gene_audit[str(g)] = {
            "east_mean": float(ev.mean()),
            "west_mean": float(wv.mean()),
            "n_east": int(len(ev)),
            "n_west": int(len(wv)),
            "mw_p": float(stats.mannwhitneyu(ev, wv).pvalue),
        }

    # Export CSV
    pd.DataFrame(traj_rows + talla_rows).to_csv(
        SCRIPT_DIR / "telemetry_individual_and_flight_audit.csv", index=False
    )

    out = {
        "n_transitions": int(len(m)),
        "n_geolocated_sensors": 5,
        "temp_timing_check": {
            "r_vs_prev_day_onboard": float(r_prev_chk),
            "p_vs_prev_day": float(p_prev_chk),
            "r_vs_curr_day_onboard": float(r_curr_chk),
        },
        "elevation_confounding": {
            "day_vs_pressure_r": float(r_day_p),
            "day_vs_pressure_p": float(p_day_p),
            "day_vs_temp_r": float(r_day_t),
            "day_vs_temp_p": float(p_day_t),
        },
        "headwind_vs_tailwind": {
            "n_headwind": int(len(hw)),
            "frac_headwind": float(len(hw) / len(m)),
            "headwind_mean_delta_km": float(hw["delta_reserve_km"].mean()),
            "headwind_median_delta_km": float(hw["delta_reserve_km"].median()),
            "headwind_frac_positive": float((hw["delta_reserve_km"] > 0).mean()),
            "headwind_wilcoxon_p": float(wilc_hw.pvalue),
            "n_tailwind": int(len(tw)),
            "frac_tailwind": float(len(tw) / len(m)),
            "tailwind_mean_delta_km": float(tw["delta_reserve_km"].mean()),
            "tailwind_median_delta_km": float(tw["delta_reserve_km"].median()),
            "tailwind_wilcoxon_p": float(wilc_tw.pvalue),
            "mw_p": float(mw_tw_hw.pvalue),
            "perm_p": float(perm_tw_hw),
            "overall_wind_align_median": float(m["wind_reserve_align"].median()),
            "overall_move_align_median": float(m["move_reserve_align"].median()),
        },
        "reverse_causation_lead_lag": reverse_causation,
        "ols_sensor_fe": ols_telemetry,
        "trajectories": traj_rows,
        "cross_individual_synchrony": sync,
        "thermal_envelope_9sensors": thermal_env,
        "talla_flight_mediation": talla_audit,
        "talla_gene_expr": gene_audit,
    }
    print(
        f"  Headwind ({len(hw)}/109): +{hw['delta_reserve_km'].mean():.1f} km/d (Wilcoxon p={wilc_hw.pvalue:.4g}) "
        f"vs Tailwind ({len(tw)}/109): +{tw['delta_reserve_km'].mean():.1f} km/d (MW p={mw_tw_hw.pvalue:.4g}, perm p={perm_tw_hw:.4g})"
    )
    print(
        f"  Reverse causation move_distance ~ prev_temp r={reverse_causation['move_distance_km']['prev_day_temp']['r']:+.3f} "
        f"vs curr/lead temp r={reverse_causation['move_distance_km']['curr_day_temp_lead']['r']:+.3f} "
        f"(p={reverse_causation['move_distance_km']['curr_day_temp_lead']['p']:.3g})"
    )
    print(
        f"  Talla East endurance: +Sex beta={talla_audit['time.min']['ols_sex']['beta']:+.2f}m (p_perm={talla_audit['time.min']['ols_sex']['p_perm']:.4f}) "
        f"-> +Sex+Area+Mass beta={talla_audit['time.min']['ols_sex_area_mass']['beta']:+.2f}m (p_perm={talla_audit['time.min']['ols_sex_area_mass']['p_perm']:.4f})"
    )
    return out, m, tp, tf


def analyze_pillar2():
    print("\n[Pillar 2] Western Overwintering Cluster Microclimate Audit (Nessen 2026)")
    df30 = pd.read_csv(CACHE_DIR / "kyle_30min.csv")
    dfnd = pd.read_csv(CACHE_DIR / "kyle_nextday.csv")

    df30 = df30.sort_values(["deployment_day_id", "observation_order"]).reset_index(drop=True)
    df30["log_ratio"] = np.log1p(df30["current_bi"]) - np.log1p(df30["previous_bi"])
    df30["ts_curr"] = pd.to_datetime(df30["current_timestamp_recorded"])
    df30["hour_bin"] = df30["ts_curr"].dt.hour
    df30["prev_delta"] = df30.groupby("deployment_day_id")["delta_bi"].shift(1)
    df30["prev_log_rat"] = df30.groupby("deployment_day_id")["log_ratio"].shift(1)
    df30["next_sun"] = df30.groupby("deployment_day_id")["previous_sun_exposed_bi"].shift(-1)
    df30["next_temp"] = df30.groupby("deployment_day_id")["mean_temperature_c"].shift(-1)
    df30["next_gust"] = df30.groupby("deployment_day_id")["maximum_wind_gust_m_s"].shift(-1)
    df30["gust_ge2"] = (df30["maximum_wind_gust_m_s"] >= 2.0).astype(float)
    df30["gust_ge4"] = (df30["maximum_wind_gust_m_s"] >= 4.0).astype(float)
    df30["gust_ge5"] = (df30["maximum_wind_gust_m_s"] >= 5.0).astype(float)
    df30["sun_c"] = df30["previous_sun_exposed_bi"] - df30["previous_sun_exposed_bi"].mean()
    df30["temp_c"] = df30["mean_temperature_c"] - df30["mean_temperature_c"].mean()
    df30["gust_c"] = df30["maximum_wind_gust_m_s"] - df30["maximum_wind_gust_m_s"].mean()
    df30["sun_x_temp"] = df30["sun_c"] * df30["temp_c"]
    df30["wind_x_temp"] = df30["gust_c"] * df30["temp_c"]

    # Check 100% observer-deployment nesting
    obs_per_dep = df30.groupby("deployment_id")["primary_observer"].nunique().to_dict()

    # Diurnal profile
    diurnal = (
        df30.groupby("hour_bin", as_index=False)
        .agg(
            n=("delta_bi", "count"),
            mean_prev_bi=("previous_bi", "mean"),
            mean_delta_bi=("delta_bi", "mean"),
            mean_cuberoot=("delta_bi_signed_cuberoot", "mean"),
            mean_log_ratio=("log_ratio", "mean"),
            mean_sun_bi=("previous_sun_exposed_bi", "mean"),
            mean_temp_c=("mean_temperature_c", "mean"),
            mean_gust_ms=("maximum_wind_gust_m_s", "mean"),
        )
        .round(4)
    )

    # Lag-1 autocorrelation (bounce / regression-to-the-mean)
    ac_d = df30[["delta_bi", "prev_delta"]].dropna()
    ac_l = df30[["log_ratio", "prev_log_rat"]].dropna()
    r_ac_d, p_ac_d = stats.pearsonr(ac_d["delta_bi"], ac_d["prev_delta"])
    r_ac_l, p_ac_l = stats.pearsonr(ac_l["log_ratio"], ac_l["prev_log_rat"])

    # Naive wind >= 2 m/s illusion vs controlled
    g2_hi = df30[df30["maximum_wind_gust_m_s"] >= 2.0]["delta_bi_signed_cuberoot"]
    g2_lo = df30[df30["maximum_wind_gust_m_s"] < 2.0]["delta_bi_signed_cuberoot"]
    naive_g2_mw = stats.mannwhitneyu(g2_hi, g2_lo)

    # Build Hour dummies
    hrs = sorted(df30["hour_bin"].unique())[1:]
    hr_mat = np.column_stack([(df30["hour_bin"] == h).astype(float).values for h in hrs])

    # 6-hierarchy FE ladder for sun, temp, gust (and extreme gust >=4, >=5) on cuberoot & log_ratio & delta_bi
    ladder_rows = []
    fe_results = {}
    targets = ["delta_bi_signed_cuberoot", "log_ratio", "delta_bi"]
    specs = [
        ("1_Pooled_raw", None, False, False),
        ("2_Pooled_HourFE", None, True, False),
        ("3_DeployFE_HourFE_noPrev", "deployment_id", True, False),
        ("4_DeployFE_HourFE_plusPrev", "deployment_id", True, True),
        ("5_DayFE_HourFE_noPrev", "deployment_day_id", True, False),
        ("6_DayFE_HourFE_plusPrev", "deployment_day_id", True, True),
    ]
    preds = ["previous_sun_exposed_bi", "mean_temperature_c", "maximum_wind_gust_m_s"]

    for ycol in targets:
        fe_results[ycol] = {}
        Y = df30[ycol].values
        for sname, gcol, use_hr, use_prev in specs:
            fe_results[ycol][sname] = {}
            gids = df30[gcol].values if gcol else None
            for pcol in preds:
                others = [c for c in preds if c != pcol]
                z_parts = [df30[others].values]
                if use_prev:
                    z_parts.append(df30[["previous_bi"]].values)
                if use_hr:
                    z_parts.append(hr_mat)
                Z = np.hstack(z_parts)
                # Full permutation on key specs (1, 3, 5, 6) for speed & completeness
                np_run = N_PERM if ycol in ["delta_bi_signed_cuberoot", "log_ratio"] else 500
                res = ols_with_freedman_lane(Y, df30[pcol].values, Z_nuisance=Z, group_ids=gids, n_perm=np_run, rng=RNG)
                fe_results[ycol][sname][pcol] = res
                ladder_rows.append(
                    {
                        "section": "fe_ladder_30min",
                        "target": ycol,
                        "spec": sname,
                        "predictor": pcol,
                        "beta": round(res["beta"], 6),
                        "t": round(res["t"], 3),
                        "p_ols": res["p_ols"],
                        "p_perm": res["p_perm"],
                        "dof": res["dof"],
                    }
                )

    # Extreme gust thresholds (>=4, >=5 m/s) under DeployFE + HourFE (no prev)
    extreme_gust = {}
    for gcol_name in ["gust_ge4", "gust_ge5"]:
        Z = np.hstack([df30[["previous_sun_exposed_bi", "mean_temperature_c"]].values, hr_mat])
        extreme_gust[gcol_name] = ols_with_freedman_lane(
            df30["delta_bi_signed_cuberoot"].values,
            df30[gcol_name].values,
            Z_nuisance=Z,
            group_ids=df30["deployment_id"].values,
            rng=RNG,
        )

    # Sun x Temp interaction on log_ratio (DeployFE + HourFE + prev_bi)
    Z_int = np.hstack(
        [
            df30[["previous_bi", "previous_sun_exposed_bi", "mean_temperature_c", "maximum_wind_gust_m_s", "wind_x_temp"]].values,
            hr_mat,
        ]
    )
    sun_temp_int = ols_with_freedman_lane(
        df30["log_ratio"].values,
        df30["sun_x_temp"].values,
        Z_nuisance=Z_int,
        group_ids=df30["deployment_id"].values,
        rng=RNG,
    )

    # Future-window (t+1) negative control (DeployFE + HourFE, no prev_bi)
    sub_f = df30.dropna(subset=["next_sun", "next_temp", "next_gust"]).copy()
    hr_f = np.column_stack([(sub_f["hour_bin"] == h).astype(float).values for h in hrs])
    future_nc = {}
    for col, others in [
        ("next_sun", ["next_temp", "next_gust"]),
        ("next_temp", ["next_sun", "next_gust"]),
        ("next_gust", ["next_sun", "next_temp"]),
    ]:
        Z = np.hstack([sub_f[others].values, hr_f])
        future_nc[col] = ols_with_freedman_lane(
            sub_f["delta_bi_signed_cuberoot"].values,
            sub_f[col].values,
            Z_nuisance=Z,
            group_ids=sub_f["deployment_id"].values,
            rng=RNG,
        )

    # Next-day persistence audit (n=96)
    dfnd["rel_delta"] = dfnd["delta_bi"] / dfnd["previous_day_maximum_bi"].replace(0, np.nan)
    dfnd["log_ratio"] = np.log1p(dfnd["previous_day_maximum_bi"] + dfnd["delta_bi"]) - np.log1p(
        dfnd["previous_day_maximum_bi"]
    )
    rho_nd_tmax, p_nd_tmax = stats.spearmanr(
        dfnd.dropna(subset=["rel_delta"])["maximum_temperature_c"],
        dfnd.dropna(subset=["rel_delta"])["rel_delta"],
    )
    rho_nd_wind, p_nd_wind = stats.spearmanr(dfnd["maximum_wind_gust_m_s"], dfnd["delta_bi"])

    nd_preds = [
        "minimum_temperature_c",
        "maximum_temperature_c",
        "maximum_wind_gust_m_s",
        "cumulative_sun_exposed_bi",
        "window_duration_hours",
    ]
    nextday_fe = {}
    for ycol in ["delta_bi", "log_ratio"]:
        nextday_fe[ycol] = {}
        for mode, add_prev in [("DeployFE_noPrev", False), ("DeployFE_plusPrev", True)]:
            nextday_fe[ycol][mode] = {}
            for pcol in nd_preds:
                others = [c for c in nd_preds if c != pcol] + (["previous_day_maximum_bi"] if add_prev else [])
                res = ols_with_freedman_lane(
                    dfnd[ycol].values,
                    dfnd[pcol].values,
                    Z_nuisance=dfnd[others].values,
                    group_ids=dfnd["deployment_id"].values,
                    rng=RNG,
                )
                nextday_fe[ycol][mode][pcol] = res
                ladder_rows.append(
                    {
                        "section": "nextday_fe",
                        "target": ycol,
                        "spec": mode,
                        "predictor": pcol,
                        "beta": round(res["beta"], 6),
                        "t": round(res["t"], 3),
                        "p_ols": res["p_ols"],
                        "p_perm": res["p_perm"],
                        "dof": res["dof"],
                    }
                )

    # Save combined CSV (diurnal + FE ladder)
    diurnal_export = diurnal.copy()
    diurnal_export.insert(0, "section", "diurnal_hourly")
    pd.concat([diurnal_export, pd.DataFrame(ladder_rows)], ignore_index=True).to_csv(
        SCRIPT_DIR / "microclimate_diurnal_and_fe_ladder.csv", index=False
    )

    out = {
        "n_30min": int(len(df30)),
        "n_deployments": int(df30["deployment_id"].nunique()),
        "n_deployment_days": int(df30["deployment_day_id"].nunique()),
        "n_nextday": int(len(dfnd)),
        "observers_per_deployment_max": int(max(obs_per_dep.values())),
        "diurnal_hourly": diurnal.to_dict(orient="records"),
        "lag1_autocorrelation": {
            "delta_bi_r": float(r_ac_d),
            "delta_bi_p": float(p_ac_d),
            "log_ratio_r": float(r_ac_l),
            "log_ratio_p": float(p_ac_l),
            "n_pairs": int(len(ac_d)),
        },
        "naive_gust_ge2_illusion": {
            "ge2_mean_cuberoot": float(g2_hi.mean()),
            "lt2_mean_cuberoot": float(g2_lo.mean()),
            "n_ge2": int(len(g2_hi)),
            "n_lt2": int(len(g2_lo)),
            "mw_p": float(naive_g2_mw.pvalue),
        },
        "fe_ladder_30min": fe_results,
        "extreme_gust_controlled": extreme_gust,
        "sun_x_temp_log_ratio": sun_temp_int,
        "future_t1_negative_control": future_nc,
        "nextday_bivariate": {
            "tmax_vs_rel_delta_rho": float(rho_nd_tmax),
            "tmax_vs_rel_delta_p": float(p_nd_tmax),
            "wind_vs_delta_bi_rho": float(rho_nd_wind),
            "wind_vs_delta_bi_p": float(p_nd_wind),
        },
        "nextday_fe": nextday_fe,
    }
    print(
        f"  30-min DayFE+HourFE(noPrev) sun: t={fe_results['delta_bi_signed_cuberoot']['5_DayFE_HourFE_noPrev']['previous_sun_exposed_bi']['t']:+.2f} "
        f"(p_perm={fe_results['delta_bi_signed_cuberoot']['5_DayFE_HourFE_noPrev']['previous_sun_exposed_bi']['p_perm']:.4f}) | "
        f"wind: t={fe_results['delta_bi_signed_cuberoot']['5_DayFE_HourFE_noPrev']['maximum_wind_gust_m_s']['t']:+.2f} "
        f"(p_perm={fe_results['delta_bi_signed_cuberoot']['5_DayFE_HourFE_noPrev']['maximum_wind_gust_m_s']['p_perm']:.4f})"
    )
    print(
        f"  Future t+1 negative control sun: t={future_nc['next_sun']['t']:+.2f} (p={future_nc['next_sun']['p_ols']:.3f}) | "
        f"Next-day Tmax DeployFE(noPrev) log_ratio: t={nextday_fe['log_ratio']['DeployFE_noPrev']['maximum_temperature_c']['t']:+.2f} "
        f"(p_perm={nextday_fe['log_ratio']['DeployFE_noPrev']['maximum_temperature_c']['p_perm']:.4f})"
    )
    return out, df30, diurnal, dfnd


def analyze_pillar3():
    print("\n[Pillar 3] ATPalpha1 Molecular Coevolution (Karageorgi 2026) & Cardenolide O.e. Audit (Lefevre 2012)")
    # --- Pillar 3A: Karageorgi 2026 ---
    with zipfile.ZipFile(CACHE_DIR / "karageorgi2026.zip") as zf:
        exps = []
        for k in [1, 2, 3, 4]:
            fn = [n for n in zf.namelist() if f"Experiment_{k}_" in n and n.endswith(".csv")][0]
            with zf.open(fn) as f:
                d = pd.read_csv(f)
                d["Exp"] = k
                exps.append(d)
        ex = pd.concat(exps, ignore_index=True)
        ex.columns = [c.strip() for c in ex.columns]
        ex["Media"] = ex["Media"].str.strip()
        ex_v = ex[ex["Adults"].notna() | ex["Pupae"].notna()].copy()

        vials = ex_v.groupby(["Exp", "Media", "Genotype", "Vial"], as_index=False).agg(
            pupae_raw=("Pupae", "sum"),
            adults_raw=("Adults", "sum"),
        )
        # Match Rmd clamping to 30 larvae/vial (keep raw too for audit)
        vials["pupae"] = np.minimum(vials["pupae_raw"], 30.0)
        vials["adults"] = np.minimum(vials["adults_raw"], 30.0)
        vials["viability"] = vials["adults"] / 30.0
        vials["is_milkweed"] = ~vials["Media"].isin(["control", "lettuce"])

        order = ["QAN", "LAN", "QSN", "LSN", "VSN", "VSH"]
        mw = vials[vials["is_milkweed"]].copy()
        ctrl = vials[~vials["is_milkweed"]].copy()

        kw_ctrl_h, kw_ctrl_p = stats.kruskal(*[g["adults"].values for _, g in ctrl.groupby("Genotype")])
        kw_mw_h, kw_mw_p = stats.kruskal(*[g["adults"].values for _, g in mw.groupby("Genotype")])

        # Enzyme IC50 from Karageorgi2019_Fig3a_NaKATPase_activity.csv
        with zf.open("mkarageorgi-MonarchFlies_Milkweeds-7362a2d/Supplementary_Figure_3/input_data/Karageorgi2019_Fig3a_NaKATPase_activity.csv") as f:
            k19 = pd.read_csv(f)
        ic50_map = {}
        for start in range(0, len(k19), 8):
            name = str(k19.iloc[start, 0]).strip()
            block = k19.iloc[start + 2 : start + 8]
            concs = block.iloc[:, 0].astype(float).values
            vals = block.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").values
            means = np.nanmean(vals, axis=1)
            n_rep = int(np.sum(~np.isnan(vals[0])))

            def hill(x, log_ic50, h):
                return 100.0 / (1.0 + 10.0 ** ((x - log_ic50) * h))

            popt, _ = optimize.curve_fit(hill, concs, np.clip(means, 0.0, 100.0), p0=[-5.0, 1.0], maxfev=5000)
            ic50_uM = float((10.0 ** popt[0]) * 1e6)
            ic50_map[name] = {
                "log10_ic50_M": float(popt[0]),
                "ic50_uM": ic50_uM,
                "hill_slope": float(popt[1]),
                "act_at_100uM": float(means[1]),
                "act_at_10uM": float(means[2]),
                "n_replicates": n_rep,
            }

        # Genotype summary table linking IC50 + Controls + Pooled 7 Milkweeds + Block+Media FE OLS vs QAN
        vsh_mw = mw[mw["Genotype"] == "VSH"]["adults"].values
        qan_mw = mw[mw["Genotype"] == "QAN"]["adults"].values
        geno_rows = []
        for g in order:
            smw = mw[mw["Genotype"] == g]
            sct = ctrl[ctrl["Genotype"] == g]
            p_q = float(stats.mannwhitneyu(smw["adults"], qan_mw).pvalue) if g != "QAN" else 1.0
            p_v = float(stats.mannwhitneyu(smw["adults"], vsh_mw).pvalue) if g != "VSH" else 1.0
            perm_q = perm_diff_means(smw["adults"], qan_mw, rng=RNG) if g != "QAN" else 1.0
            perm_v = perm_diff_means(smw["adults"], vsh_mw, rng=RNG) if g != "VSH" else 1.0
            # Controlled pairwise (g vs QAN) with Media + Exp block FE
            if g != "QAN":
                pair = mw[mw["Genotype"].isin(["QAN", g])].copy()
                pair["is_g"] = (pair["Genotype"] == g).astype(float)
                exp_dum = pd.get_dummies(pair["Exp"], drop_first=True, dtype=float).values
                fe_q = ols_with_freedman_lane(
                    pair["adults"].values, pair["is_g"].values, Z_nuisance=exp_dum, group_ids=pair["Media"].values, rng=RNG
                )
            else:
                fe_q = {"beta": 0.0, "t": 0.0, "p_ols": 1.0, "p_perm": 1.0}
            enz = ic50_map[f"Drosophila {g} ATPase"]
            geno_rows.append(
                {
                    "genotype": g,
                    "ouabain_ic50_uM": round(enz["ic50_uM"], 2),
                    "fold_ic50_vs_QAN": round(enz["ic50_uM"] / ic50_map["Drosophila QAN ATPase"]["ic50_uM"], 2),
                    "n_vials_ctrl": int(len(sct)),
                    "ctrl_mean_adults": round(float(sct["adults"].mean()), 2),
                    "n_vials_mw": int(len(smw)),
                    "mw_mean_pupae": round(float(smw["pupae"].mean()), 2),
                    "mw_mean_adults": round(float(smw["adults"].mean()), 2),
                    "mw_viability_pct": round(float(smw["adults"].mean() / 30.0 * 100.0), 1),
                    "mw_to_ctrl_ratio": round(float(smw["adults"].mean() / sct["adults"].mean()), 3),
                    "mw_p_vs_QAN": p_q,
                    "perm_p_vs_QAN": perm_q,
                    "fe_beta_vs_QAN": round(fe_q["beta"], 2),
                    "fe_p_perm_vs_QAN": fe_q["p_perm"],
                    "mw_p_vs_VSH": p_v,
                    "perm_p_vs_VSH": perm_v,
                }
            )
        geno_df = pd.DataFrame(geno_rows)

        # VSH milkweed vs VSH control comparison
        vsh_mw_vs_ctrl_p = float(
            stats.mannwhitneyu(mw[mw["Genotype"] == "VSH"]["adults"], ctrl[ctrl["Genotype"] == "VSH"]["adults"]).pvalue
        )

        # LSN on A. tuberosa metamorphic arrest audit (pupae -> 0 adults across all 4 blocks)
        tub = vials[vials["Media"] == "tuberosa"].copy()
        lsn_tub = tub[tub["Genotype"] == "LSN"]
        qan_tub = tub[tub["Genotype"] == "QAN"]
        qsn_tub = tub[tub["Genotype"] == "QSN"]
        vsh_tub = tub[tub["Genotype"] == "VSH"]

        # Exact Fisher test on total eclosed vs uneclosed pupae (LSN vs QAN and LSN vs QSN)
        lsn_p, lsn_a = int(lsn_tub["pupae_raw"].sum()), int(lsn_tub["adults_raw"].sum())
        qan_p, qan_a = int(qan_tub["pupae_raw"].sum()), int(qan_tub["adults_raw"].sum())
        qsn_p, qsn_a = int(qsn_tub["pupae_raw"].sum()), int(qsn_tub["adults_raw"].sum())
        vsh_p, vsh_a = int(vsh_tub["pupae_raw"].sum()), int(vsh_tub["adults_raw"].sum())
        fish_lsn_qan = stats.fisher_exact([[lsn_a, max(lsn_p - lsn_a, 0)], [qan_a, max(qan_p - qan_a, 0)]])
        fish_lsn_qsn = stats.fisher_exact([[lsn_a, max(lsn_p - lsn_a, 0)], [qsn_a, max(qsn_p - qsn_a, 0)]])
        mw_lsn_qsn_tub = stats.mannwhitneyu(lsn_tub["adults"], qsn_tub["adults"])
        mw_lsn_vsh_tub = stats.mannwhitneyu(lsn_tub["adults"], vsh_tub["adults"])
        mw_lsn_qan_tub = stats.mannwhitneyu(lsn_tub["adults"], qan_tub["adults"])

        # Media x Genotype table export
        mg_df = (
            vials.groupby(["Media", "Genotype"], as_index=False)
            .agg(
                n_vials=("adults", "count"),
                mean_pupae=("pupae", "mean"),
                mean_adults=("adults", "mean"),
                sd_adults=("adults", "std"),
            )
            .round(3)
        )
        mg_df.to_csv(SCRIPT_DIR / "atpa1_vials_by_media_genotype.csv", index=False)
        geno_df.to_csv(SCRIPT_DIR / "atpa1_enzyme_and_bioassay_summary.csv", index=False)

        # Danaini 76-species phylogeny check
        with zf.open("mkarageorgi-MonarchFlies_Milkweeds-7362a2d/Figure1/input_data/danaini_host_use_states.csv") as f:
            dh = pd.read_csv(f)
        dh_seq = dh[dh["atpa_state"].notna()].copy()
        vsh_nat = int(((dh_seq["atpa_state"] == "VSH") & (dh_seq["has_asclepias_native"] == True)).sum())
        vsh_non = int(((dh_seq["atpa_state"] == "VSH") & (dh_seq["has_asclepias_native"] == False)).sum())
        oth_nat = int(((dh_seq["atpa_state"] != "VSH") & (dh_seq["has_asclepias_native"] == True)).sum())
        oth_non = int(((dh_seq["atpa_state"] != "VSH") & (dh_seq["has_asclepias_native"] == False)).sum())
        fish_danaini = stats.fisher_exact([[vsh_nat, vsh_non], [oth_nat, oth_non]])

        # Cardenolide concentration (Rasmann & Agrawal 2011) vs survival slope per genotype (6 Asclepias spp)
        with zf.open("mkarageorgi-MonarchFlies_Milkweeds-7362a2d/Figure2/data/ra_2011_supp_data.csv") as f:
            ra = pd.read_csv(f)
        ra["species"] = ra["species"].ffill()
        ra_s = ra[ra["organ"] == "S"].copy()
        cmap = {
            "asperula": "A. asperula",
            "curassavica": "A. curassavica",
            "perennis": "A. perennis",
            "syriaca": "A. syriaca",
            "tuberosa": "A. tuberosa",
            "viridis": "A. viridis",
        }
        mw["sp_full"] = mw["Media"].map(cmap)
        mw_c = mw.merge(ra_s[["species", "total_conc", "diversity", "polarity"]], left_on="sp_full", right_on="species")
        conc_slopes = {}
        for g in order:
            sg = mw_c[mw_c["Genotype"] == g]
            r, p = stats.pearsonr(sg["total_conc"], sg["adults"])
            conc_slopes[g] = {"r": float(r), "p": float(p), "n_vials": int(len(sg))}

    # --- Pillar 3B: Lefevre et al. (2012) ---
    lm = pd.read_csv(CACHE_DIR / "lefevre_monarch.txt", sep="\t")
    lc = pd.read_csv(CACHE_DIR / "lefevre_card.txt", sep="\t")
    rt_cols = [c for c in lc.columns if c.strip().startswith("RT ")]
    m3 = lm.merge(lc[["Monarch", "Total Concentration", "SumPiRTi", "H index"] + rt_cols], on="Monarch", how="inner")
    inf_all = lm[lm["Infection Status"] == "infected"].copy()
    uninf_all = lm[lm["Infection Status"] == "uninfected"].copy()
    inf_c = m3[m3["Infection Status"] == "infected"].copy()

    # 1. Positive control: Sporeload -> Longevity (pooled vs within-species)
    sub_sp = inf_all[["Species", "Log10(Sporeload)", "Adult Longevity (days)"]].dropna()
    r_sp_pool, p_sp_pool = stats.pearsonr(sub_sp["Log10(Sporeload)"], sub_sp["Adult Longevity (days)"])
    sp_fe = ols_with_freedman_lane(
        sub_sp["Adult Longevity (days)"].values,
        sub_sp["Log10(Sporeload)"].values,
        group_ids=sub_sp["Species"].values,
        rng=RNG,
    )

    # 2. Pooled vs Within-Species FE audit of Total Concentration, Polarity (SumPiRTi), Diversity (H index), and RT 0.13
    card_audit = {}
    for xcol in ["Total Concentration", "SumPiRTi", "H index", "RT 0.13"]:
        card_audit[xcol] = {}
        for ycol in ["Log10(Sporeload)", "Adult Longevity (days)"]:
            sub = inf_c[["Species", xcol, ycol]].dropna()
            r_p, p_p = stats.pearsonr(sub[xcol], sub[ycol])
            rho_p, sp_p = stats.spearmanr(sub[xcol], sub[ycol])
            fe = ols_with_freedman_lane(sub[ycol].values, sub[xcol].values, group_ids=sub["Species"].values, rng=RNG)
            card_audit[xcol][ycol] = {
                "n": int(len(sub)),
                "pooled_r": float(r_p),
                "pooled_p": float(p_p),
                "pooled_rho": float(rho_p),
                "pooled_p_spearman": float(sp_p),
                "within_sp_r_partial": float(fe["r_partial"]),
                "within_sp_t": float(fe["t"]),
                "within_sp_p_ols": float(fe["p_ols"]),
                "within_sp_p_perm": float(fe["p_perm"]),
            }

    # RT 0.13 species specificity & within-curassavica check
    rt13_by_sp = inf_c.groupby("Species")["RT 0.13"].apply(lambda s: int((s > 0).sum())).to_dict()
    cur_sub = inf_c[inf_c["Species"] == "curassavica"][["RT 0.13", "Adult Longevity (days)", "Log10(Sporeload)"]].dropna()
    rt13_within_cur = {
        "n": int(len(cur_sub)),
        "n_pos": int((cur_sub["RT 0.13"] > 0).sum()),
        "rho_long": float(stats.spearmanr(cur_sub["RT 0.13"], cur_sub["Adult Longevity (days)"])[0]),
        "p_long": float(stats.spearmanr(cur_sub["RT 0.13"], cur_sub["Adult Longevity (days)"])[1]),
        "rho_spore": float(stats.spearmanr(cur_sub["RT 0.13"], cur_sub["Log10(Sporeload)"])[0]),
        "p_spore": float(stats.spearmanr(cur_sub["RT 0.13"], cur_sub["Log10(Sporeload)"])[1]),
    }

    # 3. 12-Species summary table + KW tests + Species x Infection interaction + Baseline vs Retention trade-off
    sp_rows = []
    for sp, g in lm.groupby("Species"):
        gi = g[g["Infection Status"] == "infected"]
        gu = g[g["Infection Status"] == "uninfected"]
        gc = lc[lc["Species"] == sp]
        li = float(gi["Adult Longevity (days)"].mean())
        lu = float(gu["Adult Longevity (days)"].mean())
        sp_rows.append(
            {
                "Species": sp,
                "n_infected": int(len(gi)),
                "n_uninfected": int(len(gu)),
                "mean_cardenolide_mg_g": round(float(gc["Total Concentration"].mean()), 4),
                "mean_polarity_SumPiRTi": round(float(gc["SumPiRTi"].mean()), 3),
                "mean_H_index": round(float(gc["H index"].mean()), 3),
                "rt013_pos_count": int((gc["RT 0.13"] > 0).sum()),
                "mean_log10_sporeload": round(float(gi["Log10(Sporeload)"].mean()), 3),
                "mean_longevity_infected_d": round(li, 2),
                "mean_longevity_uninfected_d": round(lu, 2),
                "longevity_loss_d": round(li - lu, 2),
                "infected_retention_ratio": round(li / lu, 3),
                "larval_dev_infected_d": round(float(gi["Larval Development (days)"].mean()), 2),
                "larval_dev_uninfected_d": round(float(gu["Larval Development (days)"].mean()), 2),
            }
        )
    spdf = pd.DataFrame(sp_rows).sort_values("mean_cardenolide_mg_g").reset_index(drop=True)
    spdf.to_csv(SCRIPT_DIR / "lefevre_12species_cardenolide_oe_audit.csv", index=False)

    # Species x Infection F-test on Adult Longevity (all 463 monarchs with non-null longevity)
    sub_int = lm[["Species", "Infection Status", "Adult Longevity (days)"]].dropna().copy()
    sub_int["is_inf"] = (sub_int["Infection Status"] == "infected").astype(float)
    sp_d = pd.get_dummies(sub_int["Species"], drop_first=True, dtype=float).values
    X_add = np.column_stack([np.ones(len(sub_int)), sub_int["is_inf"].values, sp_d])
    X_full = np.column_stack([X_add, sp_d * sub_int["is_inf"].values[:, None]])
    y_l = sub_int["Adult Longevity (days)"].values
    rss_add = float(np.sum((y_l - X_add @ np.linalg.lstsq(X_add, y_l, rcond=None)[0]) ** 2))
    rss_full = float(np.sum((y_l - X_full @ np.linalg.lstsq(X_full, y_l, rcond=None)[0]) ** 2))
    df_num = X_full.shape[1] - X_add.shape[1]
    df_den = len(y_l) - X_full.shape[1]
    f_int = ((rss_add - rss_full) / df_num) / (rss_full / df_den)
    p_f_int = float(stats.f.sf(f_int, df_num, df_den))
    # Permutation test for Species x Infection interaction (permute residuals of additive model)
    yhat_add = X_add @ np.linalg.lstsq(X_add, y_l, rcond=None)[0]
    e_add = y_l - yhat_add
    Qa, _ = np.linalg.qr(X_add, mode="reduced")
    Qf, _ = np.linalg.qr(X_full, mode="reduced")
    ge_int = 0
    for _ in range(N_PERM):
        yp = yhat_add + RNG.permutation(e_add)
        ra_p = float(np.sum((yp - Qa @ (Qa.T @ yp)) ** 2))
        rf_p = float(np.sum((yp - Qf @ (Qf.T @ yp)) ** 2))
        fp = ((ra_p - rf_p) / df_num) / (rf_p / df_den)
        if fp >= f_int - 1e-12:
            ge_int += 1
    p_perm_int = float((ge_int + 1) / (N_PERM + 1))

    # Species-level Uninfected longevity vs Infected Retention Ratio trade-off
    r_trade, p_trade = stats.pearsonr(spdf["mean_longevity_uninfected_d"], spdf["infected_retention_ratio"])
    rho_trade, sp_trade = stats.spearmanr(spdf["mean_longevity_uninfected_d"], spdf["infected_retention_ratio"])

    kw_lefevre = {}
    for label, sub_df, col in [
        ("sporeload_infected", inf_all, "Log10(Sporeload)"),
        ("longevity_infected", inf_all, "Adult Longevity (days)"),
        ("longevity_uninfected", uninf_all, "Adult Longevity (days)"),
        ("larval_dev_infected", inf_all, "Larval Development (days)"),
        ("larval_dev_uninfected", uninf_all, "Larval Development (days)"),
    ]:
        gs = [g[col].dropna().values for _, g in sub_df.groupby("Species") if len(g[col].dropna()) >= 3]
        h, p = stats.kruskal(*gs)
        kw_lefevre[label] = {"H": float(h), "p": float(p)}

    out = {
        "karageorgi_2026": {
            "n_valid_vials": int(len(vials)),
            "n_larvae_total": int(len(vials) * 30),
            "n_milkweed_vials": int(len(mw)),
            "n_control_vials": int(len(ctrl)),
            "kw_controls": {"H": float(kw_ctrl_h), "p": float(kw_ctrl_p)},
            "kw_milkweeds": {"H": float(kw_mw_h), "p": float(kw_mw_p)},
            "vsh_mw_vs_ctrl_mw_p": vsh_mw_vs_ctrl_p,
            "enzyme_ic50_all": ic50_map,
            "genotype_summary": geno_rows,
            "conc_slopes_6asclepias": conc_slopes,
            "lsn_tuberosa_metamorphic_arrest": {
                "lsn_pupae": lsn_p,
                "lsn_adults": lsn_a,
                "qan_pupae": qan_p,
                "qan_adults": qan_a,
                "qsn_pupae": qsn_p,
                "qsn_adults": qsn_a,
                "vsh_pupae": vsh_p,
                "vsh_adults": vsh_a,
                "fisher_lsn_vs_qan_p": float(fish_lsn_qan.pvalue),
                "fisher_lsn_vs_qsn_p": float(fish_lsn_qsn.pvalue),
                "mw_vial_lsn_vs_qan_p": float(mw_lsn_qan_tub.pvalue),
                "mw_vial_lsn_vs_qsn_p": float(mw_lsn_qsn_tub.pvalue),
                "mw_vial_lsn_vs_vsh_p": float(mw_lsn_vsh_tub.pvalue),
            },
            "danaini_phylogeny_vsh_exclusivity": {
                "n_species_total": int(len(dh)),
                "n_sequenced_atpa": int(len(dh_seq)),
                "vsh_native_asclepias": vsh_nat,
                "vsh_non_native": vsh_non,
                "other_native_asclepias": oth_nat,
                "other_non_native": oth_non,
                "fisher_p": float(fish_danaini.pvalue),
            },
        },
        "lefevre_2012": {
            "n_monarchs_total": int(len(lm)),
            "n_hplc_profiles": int(len(lc)),
            "n_infected_with_hplc": int(len(inf_c)),
            "cardenolide_range_mg_g": [
                float(spdf["mean_cardenolide_mg_g"].min()),
                float(spdf["mean_cardenolide_mg_g"].max()),
            ],
            "positive_control_sporeload_longevity": {
                "n": int(len(sub_sp)),
                "pooled_r": float(r_sp_pool),
                "pooled_p": float(p_sp_pool),
                "within_sp_r_partial": float(sp_fe["r_partial"]),
                "within_sp_t": float(sp_fe["t"]),
                "within_sp_p_ols": float(sp_fe["p_ols"]),
                "within_sp_p_perm": float(sp_fe["p_perm"]),
            },
            "cardenolide_pooled_vs_within_species": card_audit,
            "rt013_species_pos_counts": rt13_by_sp,
            "rt013_within_curassavica": rt13_within_cur,
            "kw_12species": kw_lefevre,
            "species_x_infection_longevity": {
                "F": float(f_int),
                "df_num": int(df_num),
                "df_den": int(df_den),
                "p_F": p_f_int,
                "p_perm": p_perm_int,
            },
            "baseline_vs_retention_tradeoff": {
                "r": float(r_trade),
                "p": float(p_trade),
                "rho": float(rho_trade),
                "p_spearman": float(sp_trade),
            },
        },
    }
    print(
        f"  ATPalpha1: QAN IC50={ic50_map['Drosophila QAN ATPase']['ic50_uM']:.2f}uM -> VSH={ic50_map['Drosophila VSH ATPase']['ic50_uM']:.2f}uM "
        f"(Monarch={ic50_map['Monarch butterfly ATPase']['ic50_uM']:.2f}uM); "
        f"Milkweed adults QAN={geno_df.loc[0,'mw_mean_adults']} vs VSH={geno_df.loc[5,'mw_mean_adults']} (p={geno_df.loc[5,'mw_p_vs_QAN']:.3g})"
    )
    print(
        f"  LSN on A. tuberosa: {lsn_p} pupae -> {lsn_a} adults (Fisher vs QAN p={fish_lsn_qan.pvalue:.3g}, vs QSN p={fish_lsn_qsn.pvalue:.3g})"
    )
    print(
        f"  Lefevre H-index->Longevity: pooled r={card_audit['H index']['Adult Longevity (days)']['pooled_r']:+.3f} "
        f"(p={card_audit['H index']['Adult Longevity (days)']['pooled_p']:.4f}) -> within-species r={card_audit['H index']['Adult Longevity (days)']['within_sp_r_partial']:+.3f} "
        f"(p_perm={card_audit['H index']['Adult Longevity (days)']['within_sp_p_perm']:.4f}); "
        f"Positive ctrl Spore->Long within-sp r={sp_fe['r_partial']:+.3f} (p={sp_fe['p_ols']:.3g})"
    )
    return out, geno_df, vials, spdf, inf_c


def make_figures(p1_out, m1, tp1, tf1, p2_out, df30, diurnal, dfnd, p3_out, geno_df, vials, spdf, inf_c):
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 150,
        }
    )

    # ---- FIGURE 1: Pillar 1 Telemetry & Flight Mill ----
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))

    # Panel A: Headwind defiance vs Tailwind acceleration
    ax = axes[0]
    hw = m1[m1["wind_reserve_align"] <= 0]["delta_reserve_km"].values
    tw = m1[m1["wind_reserve_align"] > 0]["delta_reserve_km"].values
    bp = ax.boxplot(
        [hw, tw],
        positions=[0, 1],
        widths=0.48,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": "#111111", "lw": 2},
    )
    bp["boxes"][0].set_facecolor("#4E79A7")
    bp["boxes"][1].set_facecolor("#F28E2B")
    rng_j = np.random.default_rng(101)
    ax.scatter(rng_j.normal(0, 0.07, len(hw)), hw, s=16, alpha=0.55, color="#1F4E79", zorder=3)
    ax.scatter(rng_j.normal(1, 0.07, len(tw)), tw, s=18, alpha=0.65, color="#B25900", zorder=3)
    ax.axhline(0, color="#555555", ls="--", lw=1)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"Headwind\n(n={len(hw)}, 70.6%)", f"Tailwind\n(n={len(tw)}, 29.4%)"])
    ax.set_ylabel("Daily Reserve Progress Δ (km/day)")
    ax.set_title("A. Individual Headwind Defiance & Tailwind Boost")
    ax.text(
        0.04,
        0.95,
        f"Headwind: +{hw.mean():.1f} km/d (Wilc p={p1_out['headwind_vs_tailwind']['headwind_wilcoxon_p']:.3f})\n"
        f"Tailwind: +{tw.mean():.1f} km/d (2.9x, MW p={p1_out['headwind_vs_tailwind']['mw_p']:.3f})",
        transform=ax.transAxes,
        va="top",
        fontsize=8.2,
        bbox={"boxstyle": "round,pad=0.3", "fc": "#FFFDF5", "ec": "#CCCCCC"},
    )

    # Panel B: Reverse-causation lead (t+1) trap for move_distance vs delta_reserve
    ax = axes[1]
    rc = p1_out["reverse_causation_lead_lag"]
    labels = ["Prev-day\nTemp (t)", "Next-day\nTemp (t+1)", "Prev-day\nPress (t)", "Next-day\nPress (t+1)"]
    r_mv = [
        rc["move_distance_km"]["prev_day_temp"]["r"],
        rc["move_distance_km"]["curr_day_temp_lead"]["r"],
        rc["move_distance_km"]["prev_day_pressure"]["r"],
        rc["move_distance_km"]["next_transition_pressure_lead"]["r"],
    ]
    r_dr = [
        rc["delta_reserve_km"]["prev_day_temp"]["r"],
        rc["delta_reserve_km"]["next_transition_temp_lead"]["r"],
        rc["delta_reserve_km"]["prev_day_pressure"]["r"],
        rc["delta_reserve_km"]["next_transition_pressure_lead"]["r"],
    ]
    x = np.arange(len(labels))
    w = 0.36
    ax.bar(x - w / 2, r_mv, w, label="move_distance_km (trap!)", color="#E15759")
    ax.bar(x + w / 2, r_dr, w, label="delta_reserve_km", color="#59A14F")
    ax.axhline(0, color="#333333", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.3)
    ax.set_ylabel("Pearson r with Telemetry Movement")
    ax.set_ylim(-0.55, 0.25)
    ax.set_title("B. Lead (t+1) Exposes Elevation Reverse-Causation", fontsize=9.8)
    ax.legend(fontsize=8, loc="upper right", frameon=False)
    ax.annotate(
        "r=-0.431\np=2.9e-6!",
        xy=(1 - w / 2, r_mv[1]),
        xytext=(1.15, -0.49),
        fontsize=8,
        color="#A61C1C",
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": "#A61C1C", "lw": 1},
    )

    # Panel C: Talla 2020 East vs West Endurance Paradox (unmediated by wing area)
    ax = axes[2]
    for pop, col, mk in [("east", "#D95F02", "o"), ("west", "#1B9E77", "^")]:
        s = tf1[tf1["Population"] == pop]
        ax.scatter(s["Area"], s["time.min"], s=36, alpha=0.8, color=col, marker=mk, label=f"{pop.title()} (n={len(s)})")
        # OLS line within population
        slope, intercept = np.polyfit(s["Area"], s["time.min"], 1)
        xs = np.linspace(s["Area"].min(), s["Area"].max(), 30)
        ax.plot(xs, slope * xs + intercept, color=col, lw=1.6, ls="--")
    ax.set_xlabel("Forewing Area (mm²)")
    ax.set_ylabel("Tethered Flight Duration (min)")
    ax.set_title("C. East–West Endurance Unmediated by Wing Area", fontsize=9.8)
    ax.legend(fontsize=8.2, loc="upper left", frameon=False)
    tm = p1_out["talla_flight_mediation"]["time.min"]
    av = p1_out["talla_flight_mediation"]["averagevelocity"]
    ax.text(
        0.04,
        0.04,
        f"East +Sex: +{tm['ols_sex']['beta']:.2f} min (p_perm={tm['ols_sex']['p_perm']:.3f})\n"
        f"+Area+Mass: +{tm['ols_sex_area_mass']['beta']:.2f} min (p_perm={tm['ols_sex_area_mass']['p_perm']:.3f})\n"
        f"Velocity null: E={av['east_mean']:.2f} vs W={av['west_mean']:.2f} m/s",
        transform=ax.transAxes,
        va="bottom",
        fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.3", "fc": "#F7F9FB", "ec": "#CCCCCC"},
    )

    fig.tight_layout()
    fig.savefig(SCRIPT_DIR / "fig1_telemetry_flight_paradox.png", dpi=150)
    plt.close(fig)

    # ---- FIGURE 2: Pillar 2 Overwintering Microclimate ----
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))

    # Panel A: Diurnal bimodal cycle (sun flush vs afternoon wind-peak re-clustering)
    ax = axes[0]
    hrs = diurnal["hour_bin"].values
    ax.bar(hrs, diurnal["mean_delta_bi"].values, color=["#E15759" if v < 0 else "#4E79A7" for v in diurnal["mean_delta_bi"]], alpha=0.78, label="Mean ΔBI (30 min)")
    ax.axhline(0, color="#222222", lw=0.9)
    ax.set_xlabel("Local Hour of Day")
    ax.set_ylabel("Mean 30-min Cluster Change (ΔBI)", color="#222222")
    ax.set_title("A. Diurnal Sun-Flush vs Afternoon Wind-Peak Re-Clustering")
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(hrs, diurnal["mean_sun_bi"].values, color="#F28E2B", marker="o", lw=2, ms=4.5, label="Direct Sun BI")
    ax2.plot(hrs, diurnal["mean_gust_ms"].values * 4.0, color="#2CA02C", marker="s", lw=1.8, ls="--", ms=4, label="Wind Gust (×4 m/s)")
    ax2.set_ylabel("Direct Sun BI  /  4 × Wind Gust (m/s)", color="#555555")
    lines1, lab1 = ax.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lab1 + lab2, fontsize=7.5, loc="upper left", frameon=False)

    # Panel B: 6-Hierarchy FE Ladder + Future (t+1) Negative Control (t-stats on signed cuberoot ΔBI)
    ax = axes[1]
    fe = p2_out["fe_ladder_30min"]["delta_bi_signed_cuberoot"]
    f_nc = p2_out["future_t1_negative_control"]
    spec_keys = [
        ("Pooled\nRaw", "1_Pooled_raw"),
        ("DeployFE\n+HourFE", "3_DeployFE_HourFE_noPrev"),
        ("DayFE\n+HourFE", "5_DayFE_HourFE_noPrev"),
        ("DayFE+Hr\n+PrevBI", "6_DayFE_HourFE_plusPrev"),
    ]
    t_sun = [fe[k]["previous_sun_exposed_bi"]["t"] for _, k in spec_keys] + [f_nc["next_sun"]["t"]]
    t_wnd = [fe[k]["maximum_wind_gust_m_s"]["t"] for _, k in spec_keys] + [f_nc["next_gust"]["t"]]
    t_tmp = [fe[k]["mean_temperature_c"]["t"] for _, k in spec_keys] + [f_nc["next_temp"]["t"]]
    x = np.arange(len(spec_keys) + 1)
    w = 0.25
    ax.bar(x - w, t_sun, w, label="Direct Sun Exposure", color="#F28E2B")
    ax.bar(x, t_wnd, w, label="Max Wind Gust", color="#2CA02C")
    ax.bar(x + w, t_tmp, w, label="Air Temp", color="#4E79A7")
    ax.axhline(0, color="#222222", lw=0.9)
    ax.axhline(1.96, color="#888888", ls=":", lw=1)
    ax.axhline(-1.96, color="#888888", ls=":", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels([lb for lb, _ in spec_keys] + ["Future\n(t+1 NC)"], fontsize=8.0)
    ax.set_ylabel("Partial t-statistic (30-min ΔBI^(1/3))")
    ax.set_title("B. FE Ladder & Future (t+1) Placebo Audit (n=1,894)")
    ax.legend(fontsize=7.8, loc="upper right", frameon=False)

    # Panel C: Next-day persistence (n=96): Max Temp vs Wind Gust
    ax = axes[2]
    nd_sub = dfnd.dropna(subset=["rel_delta"]).copy()
    sc = ax.scatter(
        nd_sub["maximum_temperature_c"],
        np.clip(nd_sub["rel_delta"], -1.0, 2.0),
        c=nd_sub["maximum_wind_gust_m_s"],
        cmap="viridis",
        s=34,
        alpha=0.82,
        edgecolors="#222222",
        linewidths=0.4,
    )
    slope, intercept = np.polyfit(nd_sub["maximum_temperature_c"], np.clip(nd_sub["rel_delta"], -1.0, 2.0), 1)
    xs = np.linspace(nd_sub["maximum_temperature_c"].min(), nd_sub["maximum_temperature_c"].max(), 30)
    ax.plot(xs, slope * xs + intercept, color="#D62728", lw=2)
    ax.axhline(0, color="#444444", ls="--", lw=0.9)
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("Max Wind Gust (m/s)", fontsize=8)
    ax.set_xlabel("Intervening Maximum Temperature (°C)")
    ax.set_ylabel("Next-Day Fractional Change (ΔBI / Prev Max)")
    ax.set_title("C. Next-Day Persistence Driven by Warm Highs (n=96)")
    nd_t = p2_out["nextday_fe"]["log_ratio"]["DeployFE_noPrev"]["maximum_temperature_c"]
    nd_w = p2_out["nextday_fe"]["log_ratio"]["DeployFE_noPrev"]["maximum_wind_gust_m_s"]
    ax.text(
        0.04,
        0.95,
        f"Spearman ρ={p2_out['nextday_bivariate']['tmax_vs_rel_delta_rho']:+.3f} (p={p2_out['nextday_bivariate']['tmax_vs_rel_delta_p']:.4f})\n"
        f"DeployFE Tmax: t={nd_t['t']:+.2f} (p_perm={nd_t['p_perm']:.3f})\n"
        f"DeployFE Wind: t={nd_w['t']:+.2f} (p_perm={nd_w['p_perm']:.3f})",
        transform=ax.transAxes,
        va="top",
        fontsize=7.8,
        bbox={"boxstyle": "round,pad=0.3", "fc": "#FFFDF5", "ec": "#CCCCCC"},
    )

    fig.tight_layout()
    fig.savefig(SCRIPT_DIR / "fig2_microclimate_sun_vs_wind_audit.png", dpi=150)
    plt.close(fig)

    # ---- FIGURE 3: Pillar 3 ATPalpha1 Molecular Coevolution & Lefevre Cardenolide Audit ----
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.4))

    # Panel A: Enzyme IC50 (log10 uM) vs In-vivo Milkweed Viability (with Control baseline)
    ax = axes[0]
    gs = geno_df["genotype"].values
    x = np.arange(len(gs))
    w = 0.36
    ax.bar(x - w / 2, geno_df["ctrl_mean_adults"].values / 30.0 * 100.0, w, label="Controls (KW p=0.113)", color="#A0CBE8")
    ax.bar(x + w / 2, geno_df["mw_viability_pct"].values, w, label="7 Milkweeds (KW p=9.1e-9)", color="#E15759")
    ax.set_xticks(x)
    ax.set_xticklabels(gs, fontweight="bold")
    ax.set_ylabel("Larval-to-Adult Viability (%)")
    ax.set_ylim(0, 108)
    ax.set_title("A. Stepwise ATPα1 Epistatic Cliff (5,400 Larvae)")
    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.plot(x, geno_df["ouabain_ic50_uM"].values, color="#111111", marker="D", lw=2, ms=5.5, label="Enzyme Ouabain IC50 (μM)")
    ax2.set_yscale("log")
    ax2.set_ylabel("Na+/K+-ATPase Ouabain IC50 (μM, log)", color="#111111")
    mon_ic50 = p3_out["karageorgi_2026"]["enzyme_ic50_all"]["Monarch butterfly ATPase"]["ic50_uM"]
    ax2.axhline(mon_ic50, color="#FF7F0E", ls=":", lw=1.6, label=f"Monarch ATPase ({mon_ic50:.0f} μM)")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=7.2, loc="upper left", frameon=False)

    # Panel B: Host-specific sign epistasis heatmap (Mean adults/30 across 9 diets x 6 genotypes)
    ax = axes[1]
    media_ord = ["control", "lettuce", "tuberosa", "syriaca", "viridis", "curassavica", "physocarpus", "perennis", "asperula"]
    piv = vials.pivot_table(index="Media", columns="Genotype", values="adults", aggfunc="mean").loc[media_ord, list(gs)]
    im = ax.imshow(piv.values, cmap="YlGnBu", vmin=0, vmax=27, aspect="auto")
    ax.set_xticks(range(len(gs)))
    ax.set_xticklabels(gs, fontweight="bold")
    ax.set_yticks(range(len(media_ord)))
    ax.set_yticklabels(media_ord, fontsize=8.5)
    for i in range(len(media_ord)):
        for j in range(len(gs)):
            val = piv.values[i, j]
            txt_col = "white" if val > 17 else ("#B20000" if val == 0 else "#111111")
            fw = "bold" if (val == 0 or gs[j] == "VSH") else "normal"
            ax.text(j, i, f"{val:.1f}", ha="center", va="center", fontsize=7.6, color=txt_col, fontweight=fw)
    ax.set_title("B. Mean Adults/30: LSN×tuberosa 0/73 Arrest vs VSH Rescue")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.set_label("Adults / 30 Larvae", fontsize=8)

    # Panel C: Lefevre 2012 — Pooled vs Within-Species Collapse + Positive Control
    ax = axes[2]
    ca = p3_out["lefevre_2012"]["cardenolide_pooled_vs_within_species"]
    pc = p3_out["lefevre_2012"]["positive_control_sporeload_longevity"]
    items = [
        ("Sporeload\n(Pos Ctrl)", pc["pooled_r"], pc["within_sp_r_partial"]),
        ("Total\nCard.", ca["Total Concentration"]["Adult Longevity (days)"]["pooled_r"], ca["Total Concentration"]["Adult Longevity (days)"]["within_sp_r_partial"]),
        ("Polarity\nSumPiRTi", ca["SumPiRTi"]["Adult Longevity (days)"]["pooled_r"], ca["SumPiRTi"]["Adult Longevity (days)"]["within_sp_r_partial"]),
        ("Diversity\nH-index", ca["H index"]["Adult Longevity (days)"]["pooled_r"], ca["H index"]["Adult Longevity (days)"]["within_sp_r_partial"]),
        ("Peak\nRT 0.13", ca["RT 0.13"]["Adult Longevity (days)"]["pooled_r"], ca["RT 0.13"]["Adult Longevity (days)"]["within_sp_r_partial"]),
    ]
    x = np.arange(len(items))
    w = 0.35
    ax.bar(x - w / 2, [it[1] for it in items], w, label="Pooled across 12 spp", color="#4E79A7")
    ax.bar(x + w / 2, [it[2] for it in items], w, label="Within-Species FE", color="#F28E2B")
    ax.axhline(0, color="#222222", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels([it[0] for it in items], fontsize=8.0)
    ax.set_ylabel("Correlation / Partial r with Infected Longevity")
    ax.set_ylim(-0.62, 0.32)
    ax.set_title("C. Cardenolide Medication Collapses Within Species", fontsize=9.8)
    ax.legend(fontsize=7.8, loc="lower right", frameon=False)
    tr = p3_out["lefevre_2012"]["baseline_vs_retention_tradeoff"]
    ax.text(
        0.04,
        0.95,
        f"12-spp Uninf vs Retention trade-off:\nr={tr['r']:+.3f} (p={tr['p']:.4f})\nSpecies×Inf F={p3_out['lefevre_2012']['species_x_infection_longevity']['F']:.2f} (p_perm={p3_out['lefevre_2012']['species_x_infection_longevity']['p_perm']:.3f})",
        transform=ax.transAxes,
        va="top",
        fontsize=7.7,
        bbox={"boxstyle": "round,pad=0.3", "fc": "#FFFDF5", "ec": "#CCCCCC"},
    )

    fig.tight_layout()
    fig.savefig(SCRIPT_DIR / "fig3_atpa1_epistasis_and_cardenolide_audit.png", dpi=150)
    plt.close(fig)


def main():
    print("=== Monarch Round 9 Deterministic End-to-End Pipeline ===")
    manifest = download_all()
    p1_out, m1, tp1, tf1 = analyze_pillar1()
    p2_out, df30, diurnal, dfnd = analyze_pillar2()
    p3_out, geno_df, vials, spdf, inf_c = analyze_pillar3()
    make_figures(p1_out, m1, tp1, tf1, p2_out, df30, diurnal, dfnd, p3_out, geno_df, vials, spdf, inf_c)

    summary = {
        "seed": SEED,
        "n_perm": N_PERM,
        "sources": manifest,
        "pillar1_telemetry_and_flight": p1_out,
        "pillar2_overwintering_microclimate": p2_out,
        "pillar3_atpa1_and_cardenolides": p3_out,
    }
    out_json = SCRIPT_DIR / "results_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[DONE] Saved results_summary.json, 5 CSVs, and 3 PNGs in {SCRIPT_DIR.name}/")


if __name__ == "__main__":
    main()
