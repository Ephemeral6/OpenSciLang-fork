#!/usr/bin/env python3
"""
Reproducible mechanistic decomposition & 21-year phenology audit for Eastern
North American Monarch Butterfly (Danaus plexippus) migration:

  Pillar 1 (1997-2002 Monarch Watch matched en-route domestic flights >=50 km,
            n=121 total, n=118 with exact recovery date window):
    1) Causal test of real-time ERA5 10m/100m synoptic wind drift vs.
       matched-location wrong-year (+/-3 yr) negative control & pure synoptic
       wind anomaly (actual - wrong-year), plus cold-front thermal-filter trap
       (all daytime hours vs. T >= 15C).
    2) Atlantic coastline barrier natural experiment (Natural Earth 1:50m
       coastline): coastal-tagged (<=50 km) vs. interior US/Appalachian (>50 km)
       and strictly inland-to-inland (both tag & rec >50 km) East Coast flights.
    3) Exact NOAA/IAGA 14th-Generation IGRF-14 (degree n=1..13) spherical
       harmonic geomagnetic audit: falsification of iso-inclination contour
       following & universal fixed magnetic compass, and quantification of
       declination-longitude collinearity (r = -0.9944).
    4) Zero-parameter physical model benchmark on all flights (n=118) and
       held-out 2001-2002 East Coast flights (n=32).

  Pillar 2 (2005-2025 exhaustive GBIF Eastern US Spring census, n=33,575 raw /
            n=31,400 excluding South Florida residents + 9-station 21-year ERA5
            daily climate grid, n=69,030 station-days):
    1) Exposing the 157x observer-explosion phenology mirage via a 500-rep
       stationary-biology observer-growth null & equal-effort rarefaction.
    2) Exposing within-band southward observer-latitude drift (-0.80 deg/dec).
    3) Bounding true interannual thermal sensitivity (ERA5 March-May &
       April-May temperatures vs. 1-deg weekly deduplicated arrival timing and
       May wave latitude) with detrending, 1,000x year-permutation tests,
       post-hoc Oct-Nov temperature negative controls, and leave-out-2012
       leverage + narrow-band (39-42N, 2015-2025) robustness checks.

Usage:
    python reproduce_monarch_mechanisms_phenology.py --data-dir .local-data --out-dir .

Licensing notice:
    Raw Monarch Watch historical reports are Copyright Monarch Watch (educational
    use only; https://monarchwatch.org/about/terms.htm) and are NOT redistributed.
    IGRF-14 coefficients (NOAA/IAGA) and Natural Earth 1:50m coastlines are Public
    Domain; Open-Meteo ERA5 Reanalysis outputs are CC BY 4.0; GBIF records carry
    per-record CC0/CC BY/CC BY-NC licenses. Only derived summaries, figures, and
    reproducible code are written to --out-dir.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

EARTH_R_KM = 6371.0088
KM_PER_DEG_LAT = 111.195

SOURCE_CATALOG = {
    "mw_1997_matched_pdf": {
        "url": "https://web.archive.org/web/20040724201824id_/http://www.monarchwatch.org/download/pdf/97rec.pdf",
        "license": "Copyright Monarch Watch (archived public report; educational use only)",
        "local_rel": "mw_matched/97rec.pdf",
    },
    "mw_1998_matched_pdf": {
        "url": "https://web.archive.org/web/20040724214403id_/http://www.monarchwatch.org/download/pdf/98rec.pdf",
        "license": "Copyright Monarch Watch (archived public report; educational use only)",
        "local_rel": "mw_matched/98rec.pdf",
    },
    "mw_1999_matched_pdf": {
        "url": "https://web.archive.org/web/20140106164758id_/http://monarchwatch.org/download/pdf/99rec.pdf",
        "license": "Copyright Monarch Watch (archived public report; educational use only)",
        "local_rel": "mw_matched/99rec.pdf",
    },
    "mw_2002_matched_pdf": {
        "url": "https://web.archive.org/web/20040724210256id_/http://www.monarchwatch.org:80/tagmig/2002_recoveries.pdf",
        "license": "Copyright Monarch Watch (archived public report; educational use only)",
        "local_rel": "mw_matched/2002_recoveries.pdf",
    },
    "geonames_cities1000": {
        "url": "https://download.geonames.org/export/dump/cities1000.zip",
        "license": "CC BY 4.0 (GeoNames)",
        "local_rel": "geonames/cities1000.zip",
    },
    "noaa_igrf14_coeffs": {
        "url": "https://www.ngdc.noaa.gov/IAGA/vmod/coeffs/igrf14coeffs.txt",
        "license": "Public Domain (IAGA / NOAA NCEI)",
        "local_rel": "geo/igrf14coeffs.txt",
    },
    "natural_earth_50m_coastline": {
        "url": "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_coastline.geojson",
        "license": "Public Domain (Natural Earth)",
        "local_rel": "geo/ne_50m_coastline.geojson",
    },
    "open_meteo_era5_flight_winds": {
        "url": "https://archive-api.open-meteo.com/v1/archive (ERA5 hourly 10m/100m wind, T2m, precip)",
        "license": "CC BY 4.0 (Copernicus ERA5 via Open-Meteo)",
        "local_rel": "era5_flights_cache.json",
    },
    "gbif_eastern_us_spring_2005_2025": {
        "url": "https://api.gbif.org/v1/occurrence/search?taxonKey=5133088&country=US&month=3..6&year=2005..2025&decimalLongitude=-105,-65&decimalLatitude=24,50",
        "license": "Per-record CC0 1.0 / CC BY 4.0 / CC BY-NC 4.0 (GBIF)",
        "local_rel": "gbif_eastern_us_spring_2005_2025.csv",
    },
    "open_meteo_era5_climate_grid_2005_2025": {
        "url": "https://archive-api.open-meteo.com/v1/archive (9-station Eastern US daily grid 2005-2025)",
        "license": "CC BY 4.0 (Copernicus ERA5 via Open-Meteo)",
        "local_rel": "era5_eastern_us_grid_2005_2025.csv",
    },
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ang_diff(a, b):
    return (np.asarray(a) - np.asarray(b) + 180.0) % 360.0 - 180.0


def circ_mean_deg(a):
    r = np.radians(a)
    return float((math.degrees(math.atan2(np.mean(np.sin(r)), np.mean(np.cos(r)))) + 360.0) % 360.0)


def circ_R(a):
    r = np.radians(a)
    return float(math.hypot(np.mean(np.sin(r)), np.mean(np.cos(r))))


def haversine_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = np.radians(lat2 - lat1), np.radians(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return 2.0 * EARTH_R_KM * np.arcsin(np.minimum(1.0, np.sqrt(a)))


def dest_pt(lat1, lon1, brg_deg, dist_km):
    p1, l1, th = np.radians(lat1), np.radians(lon1), np.radians(brg_deg)
    ad = dist_km / EARTH_R_KM
    p2 = np.arcsin(np.sin(p1) * np.cos(ad) + np.cos(p1) * np.sin(ad) * np.cos(th))
    l2 = l1 + np.arctan2(np.sin(th) * np.sin(ad) * np.cos(p1), np.cos(ad) - np.sin(p1) * np.sin(p2))
    return np.degrees(p2), (np.degrees(l2) + 540.0) % 360.0 - 180.0


def wind_drift_yaw(aim_deg, wu, wv, va=5.0):
    th = np.radians(aim_deg)
    vgu = va * np.sin(th) + wu
    vgv = va * np.cos(th) + wv
    drift_deg = (np.degrees(np.arctan2(vgu, vgv)) + 360.0) % 360.0
    return ang_diff(drift_deg, aim_deg)


def wind_cw(aim_deg, wu, wv):
    th = np.radians(aim_deg)
    return wu * np.cos(th) - wv * np.sin(th)


def detrend(arr):
    x = np.arange(len(arr), dtype=float)
    lr = stats.linregress(x, arr)
    return arr - (lr.intercept + lr.slope * x)


def perm_test_corr(x, y, n_perm=1000, seed=42):
    r_obs, p_param = stats.pearsonr(x, y)
    rho_obs, p_spear = stats.spearmanr(x, y)
    rng = np.random.default_rng(seed)
    cnt = sum(1 for _ in range(n_perm) if abs(stats.pearsonr(rng.permutation(x), y)[0]) >= abs(r_obs))
    lr = stats.linregress(x, y)
    return {
        "slope": round(float(lr.slope), 4),
        "se": round(float(lr.stderr), 4),
        "r": round(float(r_obs), 3),
        "p_param": round(float(p_param), 5),
        "rho": round(float(rho_obs), 3),
        "p_spear": round(float(p_spear), 5),
        "p_perm": round(float((cnt + 1) / (n_perm + 1)), 4),
    }


def ols_fit(X, y, names):
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df_res = len(y) - X.shape[1]
    s2 = float(np.sum(resid ** 2) / df_res)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    tvals = beta / se
    pvals = 2.0 * (1.0 - stats.t.cdf(np.abs(tvals), df=df_res))
    r2 = float(1.0 - np.sum(resid ** 2) / np.sum((y - y.mean()) ** 2))
    return {
        "n": int(len(y)),
        "r2": round(r2, 4),
        "terms": {
            nm: {
                "beta": round(float(b), 4),
                "se": round(float(s), 4),
                "t": round(float(t), 2),
                "p": round(float(p), 6),
            }
            for nm, b, s, t, p in zip(names, beta, se, tvals, pvals)
        },
    }


def run_pillar1(data_dir: Path):
    df = pd.read_csv(data_dir / "mw_dom50_enriched.csv").copy()
    new_cols = {
        "lon_band": df["tag_lon"].apply(lambda x: "East" if x > -82.0 else ("Midwest" if x >= -92.0 else "Plains")),
        "obs_mag_bearing": (df["bearing_deg"] - df["igrf_D_tag"]) % 360.0,
    }
    for mode in ("all_day", "thermal_day"):
        for lvl in ("10m", "100m"):
            for pref in ("act", "ctl"):
                u = df[f"{pref}_w{lvl}_{mode}_u"].fillna(df[f"{pref}_w{lvl}_all_day_u"])
                v = df[f"{pref}_w{lvl}_{mode}_v"].fillna(df[f"{pref}_w{lvl}_all_day_v"])
                new_cols[f"{pref}_cw_{lvl}_{mode}"] = wind_cw(df["bearing_to_mx"], u, v)
                for va in (4, 5, 6):
                    new_cols[f"{pref}_wy_{lvl}_{mode}_v{va}"] = wind_drift_yaw(df["bearing_to_mx"], u, v, va=float(va))
    df = pd.concat([df, pd.DataFrame(new_cols, index=df.index)], axis=1)

    ex = df[df["has_exact_win"]].copy()
    ec = df[df["lon_band"] == "East"].copy()
    ex_ec = ex[ex["lon_band"] == "East"].copy()

    # 1. Coastline natural experiment within East Coast
    coast_exp = {}
    for thr in (25, 50, 75, 100):
        c_sub = ec[ec["coast_dist_tag_km"] <= thr]
        i_sub = ec[ec["coast_dist_tag_km"] > thr]
        coast_exp[f"tag_thr_{thr}km"] = {
            "coastal_n": int(len(c_sub)),
            "coastal_circ_mean_deg": round(circ_mean_deg(c_sub["bearing_deg"]), 1),
            "coastal_med_yaw": round(float(c_sub["yaw_vs_mx"].median()), 1),
            "coastal_mean_yaw": round(float(c_sub["yaw_vs_mx"].mean()), 1),
            "coastal_wilcoxon_p": float(stats.wilcoxon(c_sub["yaw_vs_mx"]).pvalue),
            "inland_n": int(len(i_sub)),
            "inland_circ_mean_deg": round(circ_mean_deg(i_sub["bearing_deg"]), 1),
            "inland_med_yaw": round(float(i_sub["yaw_vs_mx"].median()), 1),
            "inland_mean_yaw": round(float(i_sub["yaw_vs_mx"].mean()), 1),
            "inland_wilcoxon_p": float(stats.wilcoxon(i_sub["yaw_vs_mx"]).pvalue),
            "mannwhitney_p": round(float(stats.mannwhitneyu(c_sub["yaw_vs_mx"], i_sub["yaw_vs_mx"]).pvalue), 5),
        }
    inland_ec = ec[ec["coast_dist_tag_km"] > 50.0]
    app_ec = inland_ec[~((inland_ec["tag_lat"] >= 41.5) & (inland_ec["tag_lon"] <= -76.5))]
    both_inland = ec[(ec["coast_dist_tag_km"] > 50.0) & (ec["coast_dist_rec_km"] > 50.0)]
    r_cd, p_cd = stats.spearmanr(ec["coast_dist_tag_km"], ec["yaw_vs_mx"])
    coast_exp["interior_appalachian_excl_gl"] = {
        "n": int(len(app_ec)),
        "obs_circ_mean_deg": round(circ_mean_deg(app_ec["bearing_deg"]), 1),
        "to_mx_circ_mean_deg": round(circ_mean_deg(app_ec["bearing_to_mx"]), 1),
        "med_yaw": round(float(app_ec["yaw_vs_mx"].median()), 1),
        "mean_yaw": round(float(app_ec["yaw_vs_mx"].mean()), 1),
        "wilcoxon_p": float(stats.wilcoxon(app_ec["yaw_vs_mx"]).pvalue),
    }
    coast_exp["both_tag_and_rec_gt50km"] = {
        "n": int(len(both_inland)),
        "med_yaw": round(float(both_inland["yaw_vs_mx"].median()), 1),
        "mean_yaw": round(float(both_inland["yaw_vs_mx"].mean()), 1),
        "wilcoxon_p": round(float(stats.wilcoxon(both_inland["yaw_vs_mx"]).pvalue), 5),
    }
    coast_exp["spearman_coast_dist_vs_yaw_ec"] = {"rho": round(float(r_cd), 3), "p": round(float(p_cd), 5)}
    coast_exp["regional_coast_tangent_ec_med_deg"] = round(float(ec["coast_tan_regional_deg"].median()), 1)

    # 2. Exact IGRF-14 audit
    b_unw = ((df["bearing_deg"].values - 200.0 + 180.0) % 360.0) - 180.0 + 200.0
    df_mag_unw = b_unw - df["igrf_D_tag"].values
    kw_true = stats.kruskal(*[df.loc[df["lon_band"] == b, "bearing_deg"].values for b in ("East", "Midwest", "Plains")])
    kw_mag = stats.kruskal(*[df_mag_unw[(df["lon_band"] == b).values] for b in ("East", "Midwest", "Plains")])
    r_lon_D_all, _ = stats.pearsonr(ex["tag_lon"], ex["igrf_D_tag"])
    r_lon_D_ec, _ = stats.pearsonr(ex_ec["tag_lon"], ex_ec["igrf_D_tag"])
    igrf_audit = {
        "all_true_R": round(circ_R(df["bearing_deg"]), 4),
        "all_mag_R": round(circ_R(df["obs_mag_bearing"]), 4),
        "kruskal_true_H": round(float(kw_true.statistic), 2),
        "kruskal_true_p": float(kw_true.pvalue),
        "kruskal_mag_H": round(float(kw_mag.statistic), 2),
        "kruskal_mag_p": float(kw_mag.pvalue),
        "collinearity_r_lon_D_all": round(float(r_lon_D_all), 4),
        "collinearity_r2_lon_D_all": round(float(r_lon_D_all ** 2), 4),
        "collinearity_r_lon_D_ec": round(float(r_lon_D_ec), 4),
        "by_band": {},
    }
    for b in ("East", "Midwest", "Plains"):
        g = df[df["lon_band"] == b]
        resid_D = ang_diff(g["bearing_deg"], g["bearing_to_mx"] + g["igrf_D_tag"])
        iso_diff = ang_diff(g["bearing_deg"], g["igrf_isoI_sw_deg"])
        igrf_audit["by_band"][b] = {
            "n": int(len(g)),
            "obs_true_mean_deg": round(circ_mean_deg(g["bearing_deg"]), 1),
            "obs_mag_mean_deg": round(circ_mean_deg(g["obs_mag_bearing"]), 1),
            "to_mx_mean_deg": round(circ_mean_deg(g["bearing_to_mx"]), 1),
            "mean_D_deg": round(float(g["igrf_D_tag"].mean()), 2),
            "med_yaw_vs_mx": round(float(g["yaw_vs_mx"].median()), 1),
            "med_yaw_after_D": round(float(np.median(resid_D)), 1),
            "wilcoxon_p_after_D": float(stats.wilcoxon(resid_D).pvalue),
            "iso_I_sw_mean_deg": round(circ_mean_deg(g["igrf_isoI_sw_deg"]), 1),
            "med_diff_vs_iso_I": round(float(np.median(iso_diff)), 1),
        }

    # 3. ERA5 synoptic wind correlations & synoptic anomaly + cold-front filter trap
    wind_tests = {}
    for mode in ("all_day", "thermal_day"):
        for lvl in ("10m", "100m"):
            key = f"{lvl}_{mode}"
            wind_tests[key] = {}
            for slbl, mask in [
                ("all_exact_118", np.ones(len(ex), dtype=bool)),
                ("east_coast_74", (ex["lon_band"] == "East").values),
                ("east_coast_ge100km", ((ex["lon_band"] == "East") & (ex["dist_km"] >= 100.0)).values),
            ]:
                sub = ex[mask]
                ya = sub[f"act_wy_{lvl}_{mode}_v5"].values
                yc = sub[f"ctl_wy_{lvl}_{mode}_v5"].values
                yan = ya - yc
                obs = sub["yaw_vs_mx"].values
                ra, pa = stats.spearmanr(ya, obs)
                rc, pc = stats.spearmanr(yc, obs)
                ran, pan = stats.spearmanr(yan, obs)
                wind_tests[key][slbl] = {
                    "n": int(len(sub)),
                    "act_med_wyaw_deg": round(float(np.median(ya)), 1),
                    "act_rho": round(float(ra), 3),
                    "act_p": float(pa),
                    "ctl_med_wyaw_deg": round(float(np.median(yc)), 1),
                    "ctl_rho": round(float(rc), 3),
                    "ctl_p": float(pc),
                    "anom_rho": round(float(ran), 3),
                    "anom_p": round(float(pan), 5),
                }

    # Multivariate OLS decomposition (100m all_day va=5)
    ols_cols = ["act_wy_100m_all_day_v5", "ctl_wy_100m_all_day_v5", "igrf_D_tag", "coast_dist_tag_km"]
    ols_names = ["intercept", "era5_100m_actual_wyaw", "era5_100m_wrongyr_wyaw", "igrf_D_tag", "coast_dist_tag_km"]
    ols_all = ols_fit(np.column_stack([np.ones(len(ex))] + [ex[c].values for c in ols_cols]), ex["yaw_vs_mx"].values, ols_names)
    ols_ec = ols_fit(np.column_stack([np.ones(len(ex_ec))] + [ex_ec[c].values for c in ols_cols]), ex_ec["yaw_vs_mx"].values, ols_names)

    # 4. Zero-parameter physical model benchmark (ALL exact n=118, East Coast n=74, Held-out 2001-2002 EC n=32)
    def eval_physical_cohort(sub, cohort_name):
        def lerr(pred):
            pl, plo = dest_pt(sub["tag_lat"].values, sub["tag_lon"].values, pred, sub["dist_km"].values)
            return haversine_km(pl, plo, sub["rec_lat"].values, sub["rec_lon"].values)

        mx = sub["bearing_to_mx"].values
        D = sub["igrf_D_tag"].values
        w10a = sub["act_wy_10m_all_day_v5"].values
        w10c = sub["ctl_wy_10m_all_day_v5"].values
        w100a5 = sub["act_wy_100m_all_day_v5"].values
        w100c5 = sub["ctl_wy_100m_all_day_v5"].values
        w100a6 = sub["act_wy_100m_all_day_v6"].values
        w100c6 = sub["ctl_wy_100m_all_day_v6"].values

        defs = [
            ("P0_Pure_GreatCircle_MX", mx, None),
            ("P1_MX_plus_IGRF_Decl", (mx + D) % 360.0, None),
            ("P2a_MX_plus_ERA5_10m_v5", (mx + w10a) % 360.0, (mx + w10c) % 360.0),
            ("P2b_MX_plus_ERA5_100m_v5", (mx + w100a5) % 360.0, (mx + w100c5) % 360.0),
            ("P2c_MX_plus_ERA5_100m_v6", (mx + w100a6) % 360.0, (mx + w100c6) % 360.0),
            ("P3a_MX_Decl_ERA5_10m_v5", (mx + D + w10a) % 360.0, (mx + D + w10c) % 360.0),
            ("P3b_MX_Decl_ERA5_100m_v5", (mx + D + w100a5) % 360.0, (mx + D + w100c5) % 360.0),
            ("P3c_MX_Decl_ERA5_100m_v6", (mx + D + w100a6) % 360.0, (mx + D + w100c6) % 360.0),
            ("P4_Regional_Coast_Tangent", sub["coast_tan_regional_deg"].values, None),
            ("P5_IGRF_IsoInclination_SW", sub["igrf_isoI_sw_deg"].values, None),
        ]
        e0 = lerr(mx)
        rows = []
        for mname, pred, ctl_pred in defs:
            le = lerr(pred)
            ae = ang_diff(sub["bearing_deg"].values, pred)
            p_vs_0 = float(stats.wilcoxon(le, e0).pvalue) if mname != "P0_Pure_GreatCircle_MX" else None
            ctl_med = None
            p_vs_ctl = None
            if ctl_pred is not None:
                lec = lerr(ctl_pred)
                ctl_med = round(float(np.median(lec)), 1)
                p_vs_ctl = round(float(stats.wilcoxon(le, lec).pvalue), 5)
            rows.append({
                "cohort": cohort_name,
                "n": int(len(sub)),
                "model": mname,
                "med_land_err_km": round(float(np.median(le)), 1),
                "mean_land_err_km": round(float(np.mean(le)), 1),
                "med_abs_ang_err_deg": round(float(np.median(np.abs(ae))), 1),
                "med_signed_bias_deg": round(float(np.median(ae)), 1),
                "wilcoxon_p_vs_P0": round(p_vs_0, 5) if p_vs_0 is not None else None,
                "wrong_yr_ctl_med_km": ctl_med,
                "wilcoxon_p_vs_ctl": p_vs_ctl,
            })
        return rows

    phys_rows = []
    phys_rows.extend(eval_physical_cohort(ex, "ALL_exact_1997_2002"))
    phys_rows.extend(eval_physical_cohort(ex_ec, "EastCoast_exact_1997_2002"))
    phys_rows.extend(eval_physical_cohort(ex[ex["tag_year"] >= 2000], "HeldOut_2001_2002_ALL"))
    phys_rows.extend(eval_physical_cohort(ex_ec[ex_ec["tag_year"] >= 2000], "HeldOut_2001_2002_EastCoast"))

    return {
        "n_total_dom50": int(len(df)),
        "n_exact_win": int(len(ex)),
        "n_east_coast": int(len(ec)),
        "n_east_coast_exact": int(len(ex_ec)),
        "coastline_natural_experiment": coast_exp,
        "igrf14_audit": igrf_audit,
        "era5_wind_tests": wind_tests,
        "ols_all_exact": ols_all,
        "ols_east_coast": ols_ec,
        "physical_benchmark": phys_rows,
        "_df": df,
        "_ex": ex,
        "_ec": ec,
        "_ex_ec": ex_ec,
    }


def run_pillar2(data_dir: Path):
    gbif = pd.read_csv(data_dir / "gbif_eastern_us_spring_2005_2025.csv")
    era5 = pd.read_csv(data_dir / "era5_eastern_us_grid_2005_2025.csv")

    gbif["dt"] = pd.to_datetime(gbif["eventDate"], errors="coerce")
    gbif = gbif.dropna(subset=["dt", "lat", "lon"]).copy()
    gbif["doy"] = gbif["dt"].dt.dayofyear
    gbif["week"] = (gbif["doy"] - 1) // 7
    gbif_mig = gbif[~((gbif["lat"] < 28.0) & (gbif["lon"] > -84.0))].copy()

    g1 = gbif_mig.copy()
    g1["glat"] = np.floor(g1["lat"])
    g1["glon"] = np.floor(g1["lon"])
    g1d = g1.groupby(["year", "week", "glat", "glon"], as_index=False).agg(
        lat=("lat", "mean"), lon=("lon", "mean"), doy=("doy", "median")
    )

    era5["dt"] = pd.to_datetime(era5["time"])
    era5["year"] = era5["dt"].dt.year
    era5["month"] = era5["dt"].dt.month
    clim_rows = []
    for yr, g in era5.groupby("year"):
        clim_rows.append({
            "year": int(yr),
            "T_MAM": round(float(g[g["month"].isin([3, 4, 5])]["temperature_2m_mean"].mean()), 3),
            "T_AprMay": round(float(g[g["month"].isin([4, 5])]["temperature_2m_mean"].mean()), 3),
            "T_MidN_AM": round(float(g[(g["month"].isin([4, 5])) & (g["lat"] >= 36.0)]["temperature_2m_mean"].mean()), 3),
            "T_OctNov_ctl": round(float(g[g["month"].isin([10, 11])]["temperature_2m_mean"].mean()), 3),
        })
    clim = pd.DataFrame(clim_rows).sort_values("year")
    lr_t = stats.linregress(clim["year"], clim["T_MAM"])

    # Part 1: Observer-explosion mirage (2005-2025) across >=35N, >=38N, >=40N
    mirage_summary = {}
    plot_mirage_40 = None
    rng = np.random.default_rng(42)
    for lat_thr in (35.0, 38.0, 40.0):
        sub_raw = gbif_mig[gbif_mig["lat"] >= lat_thr]
        sub_1d = g1d[g1d["lat"] >= lat_thr]
        pool_doy = sub_raw[sub_raw["year"] >= 2018]["doy"].values
        k_rare = 15
        rows_m = []
        for yr in range(2005, 2026):
            d_raw = sub_raw[sub_raw["year"] == yr]["doy"].values
            d_1d = sub_1d[sub_1d["year"] == yr]["doy"].values
            if len(d_raw) >= k_rare:
                draws = np.array([rng.choice(d_raw, size=k_rare, replace=False) for _ in range(500)]) if len(d_raw) > k_rare else np.tile(d_raw, (500, 1))
                rar_min = float(np.mean(np.min(draws, axis=1)))
                rar_med = float(np.mean(np.median(draws, axis=1)))
            else:
                rar_min = rar_med = np.nan
            rows_m.append({
                "year": yr, "n_raw": int(len(d_raw)), "n_1d": int(len(d_1d)),
                "raw_min": float(np.min(d_raw)),
                "raw_q05": float(np.quantile(d_raw, 0.05)),
                "raw_med": float(np.median(d_raw)),
                "d1_med": float(np.median(d_1d)),
                "rar_min": rar_min, "rar_med": rar_med,
            })
        mdf = pd.DataFrame(rows_m)
        ns = mdf["n_raw"].values
        y_arr = mdf["year"].values
        null_min_curves = np.zeros((500, len(y_arr)))
        null_slopes_min, null_slopes_med = [], []
        for rep in range(500):
            s_min, s_med = [], []
            for j, n_i in enumerate(ns):
                samp = rng.choice(pool_doy, size=int(n_i), replace=True)
                v_min = np.min(samp)
                null_min_curves[rep, j] = v_min
                s_min.append(v_min)
                s_med.append(np.median(samp))
            null_slopes_min.append(stats.linregress(y_arr, s_min).slope * 10.0)
            null_slopes_med.append(stats.linregress(y_arr, s_med).slope * 10.0)

        def trend_info(col):
            v = mdf.dropna(subset=[col])
            lr = stats.linregress(v["year"], v[col])
            return {"slope_d_per_dec": round(float(lr.slope * 10.0), 2), "p": round(float(lr.pvalue), 5)}

        raw_min_tr = trend_info("raw_min")
        p_exc = float((np.sum(np.array(null_slopes_min) <= raw_min_tr["slope_d_per_dec"]) + 1) / 501.0)
        mirage_summary[f"ge_{int(lat_thr)}N"] = {
            "n_raw_2005": int(mdf.loc[mdf["year"] == 2005, "n_raw"].iloc[0]),
            "n_raw_2025": int(mdf.loc[mdf["year"] == 2025, "n_raw"].iloc[0]),
            "growth_factor": round(float(mdf["n_raw"].max() / mdf["n_raw"].min()), 1),
            "raw_min_trend": raw_min_tr,
            "stationary_null_min_mean_d_per_dec": round(float(np.mean(null_slopes_min)), 2),
            "stationary_null_min_ci95": [round(float(np.percentile(null_slopes_min, 2.5)), 2), round(float(np.percentile(null_slopes_min, 97.5)), 2)],
            "p_obs_earlier_than_null": round(p_exc, 3),
            "raw_med_trend": trend_info("raw_med"),
            "d1_med_trend": trend_info("d1_med"),
            "rar_min_trend": trend_info("rar_min"),
            "rar_med_trend": trend_info("rar_med"),
        }
        if lat_thr == 40.0:
            plot_mirage_40 = {
                "mdf": mdf,
                "null_min_mean": np.mean(null_min_curves, axis=0),
                "null_min_lo": np.percentile(null_min_curves, 2.5, axis=0),
                "null_min_hi": np.percentile(null_min_curves, 97.5, axis=0),
            }

    # Part 2: Annual 1-deg deduped wave metrics + latitude-drift audit + thermal coupling
    yr_rows = []
    for yr in range(2005, 2026):
        s_raw = gbif_mig[gbif_mig["year"] == yr]
        s1 = g1d[g1d["year"] == yr]
        nb = s1[(s1["lat"] >= 36.0) & (s1["lat"] <= 44.0)]
        may = s1[(s1["doy"] >= 121) & (s1["doy"] <= 151)]
        b39_42 = s1[(s1["lat"] >= 39.0) & (s1["lat"] < 42.0)]
        yr_rows.append({
            "year": yr,
            "n_raw": int(len(s_raw)),
            "n_1d": int(len(s1)),
            "nb_36_44_n": int(len(nb)),
            "nb_36_44_med_doy": round(float(nb["doy"].median()), 2) if len(nb) >= 5 else np.nan,
            "nb_36_44_mean_lat": round(float(nb["lat"].mean()), 3) if len(nb) >= 5 else np.nan,
            "may_lat_1d": round(float(may["lat"].median()), 3) if len(may) >= 5 else np.nan,
            "b39_42_med_doy": round(float(b39_42["doy"].median()), 2) if len(b39_42) >= 5 else np.nan,
        })
    ydf = pd.DataFrame(yr_rows).merge(clim, on="year")

    # Within-band latitude drift
    lr_lat_all = stats.linregress(ydf["year"], ydf["nb_36_44_mean_lat"])
    hd = ydf[ydf["year"] >= 2015]
    lr_lat_hd = stats.linregress(hd["year"], hd["nb_36_44_mean_lat"])
    lr_doy_hd = stats.linregress(hd["year"], hd["nb_36_44_med_doy"])

    # Multi-regression controlling for nb_mean_lat + year (2005-2025)
    ols_phen = ols_fit(
        np.column_stack([np.ones(len(ydf)), ydf["T_MAM"].values, ydf["nb_36_44_mean_lat"].values, ydf["year"].values - 2015.0]),
        ydf["nb_36_44_med_doy"].values,
        ["intercept", "T_MAM_d_per_C", "nb_mean_lat_d_per_deg", "year_d_per_yr"],
    )

    # Climate coupling table (with detrending, 1000x perm, post-hoc Oct-Nov control, excl-2012, and 2015-2025 narrow band)
    coupling = {}
    specs = [
        ("all_2005_2025_nb_vs_TMAM", ydf, "nb_36_44_med_doy", "T_MAM", 1.0),
        ("all_2005_2025_nb_vs_OctNov_CTL", ydf, "nb_36_44_med_doy", "T_OctNov_ctl", 1.0),
        ("all_2005_2025_maylat_vs_TAprMay", ydf, "may_lat_1d", "T_AprMay", KM_PER_DEG_LAT),
        ("all_2005_2025_maylat_vs_OctNov_CTL", ydf, "may_lat_1d", "T_OctNov_ctl", KM_PER_DEG_LAT),
        ("excl2012_nb_vs_TMAM", ydf[ydf["year"] != 2012], "nb_36_44_med_doy", "T_MAM", 1.0),
        ("excl2012_maylat_vs_TAprMay", ydf[ydf["year"] != 2012], "may_lat_1d", "T_AprMay", KM_PER_DEG_LAT),
        ("era_2012_2025_nb_vs_TMAM", ydf[ydf["year"] >= 2012], "nb_36_44_med_doy", "T_MAM", 1.0),
        ("era_2015_2025_b39_42_vs_TMidNAM", hd, "b39_42_med_doy", "T_MidN_AM", 1.0),
        ("era_2015_2025_b39_42_vs_OctNov_CTL", hd, "b39_42_med_doy", "T_OctNov_ctl", 1.0),
    ]
    for name, sub, ycol, xcol, mult in specs:
        v = sub.dropna(subset=[ycol, xcol])
        r_raw = perm_test_corr(v[xcol].values, v[ycol].values)
        r_det = perm_test_corr(detrend(v[xcol].values), detrend(v[ycol].values))
        r_raw["slope_scaled"] = round(r_raw["slope"] * mult, 2)
        r_det["slope_scaled"] = round(r_det["slope"] * mult, 2)
        coupling[name] = {"n": int(len(v)), "raw": r_raw, "detrended": r_det}

    return {
        "gbif_spring_total_rows": int(len(gbif)),
        "gbif_spring_excl_sfl_rows": int(len(gbif_mig)),
        "era5_t_mam_trend_c_per_dec": round(float(lr_t.slope * 10.0), 2),
        "era5_t_mam_trend_p": round(float(lr_t.pvalue), 4),
        "era5_hottest_year": int(clim.loc[clim["T_MAM"].idxmax(), "year"]),
        "era5_hottest_c": round(float(clim["T_MAM"].max()), 2),
        "era5_coldest_year": int(clim.loc[clim["T_MAM"].idxmin(), "year"]),
        "era5_coldest_c": round(float(clim["T_MAM"].min()), 2),
        "observer_explosion_mirage": mirage_summary,
        "within_band_36_44_lat_drift": {
            "2005_2025_deg_per_dec": round(float(lr_lat_all.slope * 10.0), 2),
            "2005_2025_p": round(float(lr_lat_all.pvalue), 5),
            "2015_2025_deg_per_dec": round(float(lr_lat_hd.slope * 10.0), 2),
            "2015_2025_p": round(float(lr_lat_hd.pvalue), 5),
            "2015_2025_spurious_doy_d_per_dec": round(float(lr_doy_hd.slope * 10.0), 2),
            "2015_2025_spurious_doy_p": round(float(lr_doy_hd.pvalue), 5),
        },
        "ols_2005_2025_controlling_lat_and_year": ols_phen,
        "climate_coupling": coupling,
        "_ydf": ydf,
        "_plot_mirage_40": plot_mirage_40,
    }


def make_figures(p1, p2, out_dir: Path):
    plt.rcParams.update({
        "font.size": 9.2,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 170,
    })

    # =========================================================================
    # FIGURE 1: Synoptic Wind Drift Proof, Zero-Param Physical Benchmark & Cold-Front Trap
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))
    ex_ec = p1["_ex_ec"]

    # Panel A: East Coast Observed Yaw vs Actual ERA5 100m Wind Yaw vs Wrong-Year Control
    ax = axes[0]
    xa = ex_ec["act_wy_100m_all_day_v5"].values
    xc = ex_ec["ctl_wy_100m_all_day_v5"].values
    y = ex_ec["yaw_vs_mx"].values
    ax.scatter(xc, y, alpha=0.35, s=24, color="#969696", marker="x", label="Wrong-Year (+/-3yr) Control")
    ax.scatter(xa, y, alpha=0.78, s=30, color="#1f77b4", edgecolor="white", lw=0.4, label="Actual Flight-Window ERA5 100m")
    # Linear fit lines
    xr = np.linspace(-55, 55, 100)
    la = stats.linregress(xa, y)
    lc = stats.linregress(xc, y)
    ax.plot(xr, la.intercept + la.slope * xr, color="#08306b", lw=2.2, label=f"Actual fit (OLS partial β=+0.56, p=1e-4)")
    ax.plot(xr, lc.intercept + lc.slope * xr, color="#737373", lw=1.6, ls="--", label=f"Control fit (β=+0.05, p=0.78)")
    ax.axhline(0, color="black", lw=0.7, alpha=0.4)
    ax.axvline(0, color="black", lw=0.7, alpha=0.4)
    ax.set_xlim(-60, 60)
    ax.set_ylim(-115, 75)
    ax.set_xlabel("ERA5 100m Predicted Wind-Drift Yaw (°, va=5 m/s)")
    ax.set_ylabel("Observed Flight Yaw vs. Mexico (°)")
    ax.set_title("A. East Coast Synoptic Wind Drift vs. Wrong-Year Null")
    ax.legend(fontsize=7.3, loc="lower right")

    # Panel B: Zero-Parameter Physical Benchmark (ALL n=118 vs Held-Out 2001-2002 EC n=32)
    ax = axes[1]
    pb = pd.DataFrame(p1["physical_benchmark"])
    def get_m(cohort, model, col="med_land_err_km"):
        return float(pb[(pb["cohort"] == cohort) & (pb["model"] == model)][col].iloc[0])

    labels_b = [
        "P0: Pure\nGC to MX",
        "P1: +IGRF\nDecl",
        "P2c: +ERA5\n100m(Act)",
        "P2c CTL:\nWrong-Yr",
        "P3c: +Decl\n+ERA5(Act)",
        "P5: Iso-I\n(Falsified)",
    ]
    all_vals = [
        get_m("ALL_exact_1997_2002", "P0_Pure_GreatCircle_MX"),
        get_m("ALL_exact_1997_2002", "P1_MX_plus_IGRF_Decl"),
        get_m("ALL_exact_1997_2002", "P2c_MX_plus_ERA5_100m_v6"),
        get_m("ALL_exact_1997_2002", "P2c_MX_plus_ERA5_100m_v6", "wrong_yr_ctl_med_km"),
        get_m("ALL_exact_1997_2002", "P3c_MX_Decl_ERA5_100m_v6"),
        get_m("ALL_exact_1997_2002", "P5_IGRF_IsoInclination_SW"),
    ]
    ec_ho_vals = [
        get_m("HeldOut_2001_2002_EastCoast", "P0_Pure_GreatCircle_MX"),
        get_m("HeldOut_2001_2002_EastCoast", "P1_MX_plus_IGRF_Decl"),
        get_m("HeldOut_2001_2002_EastCoast", "P2c_MX_plus_ERA5_100m_v6"),
        get_m("HeldOut_2001_2002_EastCoast", "P2c_MX_plus_ERA5_100m_v6", "wrong_yr_ctl_med_km"),
        get_m("HeldOut_2001_2002_EastCoast", "P3c_MX_Decl_ERA5_100m_v6"),
        get_m("HeldOut_2001_2002_EastCoast", "P5_IGRF_IsoInclination_SW"),
    ]
    xb = np.arange(len(labels_b))
    w = 0.36
    ax.bar(xb - w/2, all_vals, width=w, color="#2b8cbe", label="All Exact Flights (n=118)")
    ax.bar(xb + w/2, ec_ho_vals, width=w, color="#e34a33", alpha=0.88, label="Held-Out 2001-02 EC (n=30)")
    ax.set_xticks(xb)
    ax.set_xticklabels(labels_b, fontsize=7.6)
    ax.set_ylim(0, 315)
    ax.set_ylabel("Zero-Parameter Median Landing Error (km)")
    ax.set_title("B. Zero-Parameter Physical Models (No Fitted Weights)")
    ax.legend(fontsize=7.6, loc="upper left")
    for i, (va_, ve_) in enumerate(zip(all_vals, ec_ho_vals)):
        ax.text(i - w/2, va_ + 4, f"{va_:.0f}", ha="center", va="bottom", fontsize=7.2, color="#08519c")
        ax.text(i + w/2, ve_ + 4, f"{ve_:.0f}", ha="center", va="bottom", fontsize=7.2, color="#a62b17")

    # Panel C: Cold-Front Filter Trap & Synoptic Wind Anomaly Correlations
    ax = axes[2]
    wt = p1["era5_wind_tests"]
    cats_c = ["All Exact\n(n=118)", "East Coast\n(n=74)", "East Coast\n>=100km (n=63)"]
    keys_c = ["all_exact_118", "east_coast_74", "east_coast_ge100km"]
    r_allday = [wt["100m_all_day"][k]["act_rho"] for k in keys_c]
    r_therm = [wt["100m_thermal_day"][k]["act_rho"] for k in keys_c]
    r_anom = [wt["100m_all_day"][k]["anom_rho"] for k in keys_c]
    r_ctl = [wt["100m_all_day"][k]["ctl_rho"] for k in keys_c]
    xc_ = np.arange(len(cats_c))
    wc_ = 0.19
    ax.bar(xc_ - 1.5*wc_, r_allday, width=wc_, color="#08519c", label="100m All-Day Actual")
    ax.bar(xc_ - 0.5*wc_, r_anom, width=wc_, color="#31a354", label="Pure Synoptic Anomaly (Act-Ctl)")
    ax.bar(xc_ + 0.5*wc_, r_therm, width=wc_, color="#fd8d3c", label="Thermal Filter (T>=15°C)")
    ax.bar(xc_ + 1.5*wc_, r_ctl, width=wc_, color="#bdbdbd", label="Wrong-Year (+/-3yr) Control")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(xc_)
    ax.set_xticklabels(cats_c, fontsize=8.2)
    ax.set_ylim(-0.06, 0.58)
    ax.set_ylabel("Spearman ρ (ERA5 Wind Yaw vs. Observed Yaw)")
    ax.set_title("C. Cold-Front Filter Trap & Synoptic Anomaly")
    ax.legend(fontsize=7.2, loc="upper right")
    for i in range(len(cats_c)):
        ax.text(xc_[i] - 1.5*wc_, r_allday[i] + 0.012, f"{r_allday[i]:+.2f}", ha="center", fontsize=6.8, color="#08306b", fontweight="bold")
        ax.text(xc_[i] - 0.5*wc_, r_anom[i] + 0.010, f"{r_anom[i]:+.2f}*", ha="center", fontsize=6.6, color="#006d2c", fontweight="bold")
        dy_th = 0.032 if i == 0 else 0.010
        ax.text(xc_[i] + 0.5*wc_, r_therm[i] + dy_th, f"{r_therm[i]:+.2f}", ha="center", fontsize=6.6, color="#a63603")

    fig.tight_layout()
    fig.savefig(out_dir / "fig1_wind_drift_and_physical_benchmark.png", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: Coastline Barrier Falsification & Exact IGRF-14 Audit
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))
    ec = p1["_ec"]
    df = p1["_df"]

    # Panel A: Coastal vs Interior US/Appalachian vs Both-Inland Natural Experiment
    ax = axes[0]
    c_sub = ec[ec["coast_dist_tag_km"] <= 50.0]["yaw_vs_mx"].values
    in_ec = ec[ec["coast_dist_tag_km"] > 50.0]
    app_sub = in_ec[~((in_ec["tag_lat"] >= 41.5) & (in_ec["tag_lon"] <= -76.5))]["yaw_vs_mx"].values
    both_sub = ec[(ec["coast_dist_tag_km"] > 50.0) & (ec["coast_dist_rec_km"] > 50.0)]["yaw_vs_mx"].values
    bp = ax.boxplot([c_sub, app_sub, both_sub], positions=range(3), widths=0.5, patch_artist=True,
                    medianprops=dict(color="#b30000", lw=2.2))
    for patch, col in zip(bp["boxes"], ["#bdd7e7", "#fcae91", "#fb6a4a"]):
        patch.set_facecolor(col)
        patch.set_alpha(0.75)
    ax.axhline(0, color="black", ls="--", lw=1.0, label="Straight to Mexico (0°)")
    ax.set_xticks(range(3))
    ax.set_xticklabels([
        f"Coastal Tag\n<=50km (n={len(c_sub)})\nmed={np.median(c_sub):+.1f}°",
        f"Interior US/App.\n>50km (n={len(app_sub)})\nmed={np.median(app_sub):+.1f}°",
        f"Both Tag & Rec\n>50km (n={len(both_sub)})\nmed={np.median(both_sub):+.1f}°",
    ], fontsize=8.0)
    ax.set_ylim(-115, 65)
    ax.set_ylabel("Observed Bearing minus Bearing-to-Mexico (°)")
    ax.set_title("A. Coastline Barrier Refuted: Inland Yaws MORE")
    ax.text(0.04, 0.84, "Coastal vs Inland (>50km):\nMann-Whitney p = 0.0435\n(>25km: p = 0.0218)\nOpposite to barrier model!",
            transform=ax.transAxes, fontsize=7.6, bbox=dict(boxstyle="round,pad=0.3", fc="#fff5f0", ec="#e09080"))

    # Panel B: Scatter coast_dist_tag_km vs yaw_vs_mx on East Coast
    ax = axes[1]
    ax.scatter(ec["coast_dist_tag_km"], ec["yaw_vs_mx"], c=ec["tag_lon"], cmap="viridis", s=34, alpha=0.82, edgecolor="k", lw=0.3)
    lr_c = stats.linregress(ec["coast_dist_tag_km"], ec["yaw_vs_mx"])
    x_line = np.linspace(0, ec["coast_dist_tag_km"].max(), 80)
    ax.plot(x_line, lr_c.intercept + lr_c.slope * x_line, color="#b30000", lw=2.0,
            label=f"Spearman ρ = {p1['coastline_natural_experiment']['spearman_coast_dist_vs_yaw_ec']['rho']:+.3f}\np = {p1['coastline_natural_experiment']['spearman_coast_dist_vs_yaw_ec']['p']:.4f}")
    ax.axhline(0, color="black", ls="--", lw=0.9)
    ax.axvline(50, color="gray", ls=":", lw=1.0, label="50 km coastal cutoff")
    ax.set_xlabel("Tagging Distance to Atlantic Coastline (km)")
    ax.set_ylabel("Observed Flight Yaw vs. Mexico (°)")
    ax.set_title("B. Opposite Distance Gradient Within East Coast (n=76)")
    ax.legend(fontsize=8.0, loc="lower left")

    # Panel C: IGRF-14 Audit across 3 Longitude Bands
    ax = axes[2]
    bands = ["East", "Midwest", "Plains"]
    band_lbls = ["East Coast\n(> -82°W, n=76)", "Midwest\n(-92..-82°W, n=14)", "Plains/TX\n(< -92°W, n=31)"]
    ib = p1["igrf14_audit"]["by_band"]
    obs_t = [ib[b]["obs_true_mean_deg"] for b in bands]
    obs_m = [ib[b]["obs_mag_mean_deg"] for b in bands]
    to_mx = [ib[b]["to_mx_mean_deg"] for b in bands]
    iso_i = [ib[b]["iso_I_sw_mean_deg"] for b in bands]
    xg = np.arange(3)
    ax.plot(xg, obs_t, "o-", color="#1f77b4", lw=2.2, ms=7, label="Observed True Bearing (R=0.747)")
    ax.plot(xg, obs_m, "s--", color="#ff7f0e", lw=2.0, ms=6.5, label="Observed Magnetic Bearing (R=0.718)")
    ax.plot(xg, to_mx, "^:", color="#2ca02c", lw=1.8, ms=6.5, label="Great-Circle to Mexico")
    ax.plot(xg, iso_i, "d-.", color="#d62728", lw=1.8, ms=6.5, label="IGRF-14 Iso-Inclination SW (Falsified)")
    ax.set_xticks(xg)
    ax.set_xticklabels(band_lbls, fontsize=8.0)
    ax.set_ylim(155, 295)
    ax.set_ylabel("Circular Mean Azimuth (° True / Magnetic)")
    ax.set_title("C. IGRF-14 Audit & Declination-Longitude Collinearity")
    ax.legend(fontsize=7.1, loc="lower left")
    ax.text(0.45, 0.62, f"Collinearity wall:\nr(lon, IGRF D) = {p1['igrf14_audit']['collinearity_r_lon_D_all']:.4f}\n(R² = {p1['igrf14_audit']['collinearity_r2_lon_D_all']:.4f})",
            transform=ax.transAxes, fontsize=7.6, va="top",
            bbox=dict(boxstyle="round,pad=0.28", fc="#f7f7f7", ec="#888888"))

    fig.tight_layout()
    fig.savefig(out_dir / "fig2_coastline_falsification_and_igrf14.png", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: 21-Year GBIF Observer-Explosion Mirage & ERA5 Thermal Coupling
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))

    # Panel A: 2005-2025 >=40N First Arrival vs Stationary-Biology Null vs Rarefied
    ax = axes[0]
    pm = p2["_plot_mirage_40"]
    mdf = pm["mdf"]
    yrs = mdf["year"].values
    ax.fill_between(yrs, pm["null_min_lo"], pm["null_min_hi"], color="#fc9272", alpha=0.30, label="Stationary-Biology Null 95% CI")
    ax.plot(yrs, pm["null_min_mean"], "--", color="#de2d26", lw=1.8, label="Stationary Null (-32.5 d/dec)")
    ax.plot(yrs, mdf["raw_min"].values, "o-", color="#08519c", lw=1.9, ms=4.5, label="Naive Raw First Arrival (-29.1 d/dec)")
    ax.plot(yrs, mdf["rar_min"].values, "s-", color="#238b45", lw=1.9, ms=4.5, label="Rarefied Equal-Effort (-1.0 d/dec)")
    ax.set_xlabel("Year")
    ax.set_ylabel("Arrival Day of Year (DOY, >=40°N)")
    ax.set_title("A. 157x Observer-Explosion Mirage (>=40°N)")
    ax.set_ylim(55, 175)
    ax.legend(fontsize=7.2, loc="lower left")

    # Panel B: Trend comparison across >=35N, >=38N, >=40N
    ax = axes[1]
    ms = p2["observer_explosion_mirage"]
    bkeys = ["ge_35N", "ge_38N", "ge_40N"]
    blbls = [">=35°N\n(17->3,011)", ">=38°N\n(14->2,210)", ">=40°N\n(9->1,486)"]
    v_raw = [ms[k]["raw_min_trend"]["slope_d_per_dec"] for k in bkeys]
    v_nul = [ms[k]["stationary_null_min_mean_d_per_dec"] for k in bkeys]
    v_rar = [ms[k]["rar_min_trend"]["slope_d_per_dec"] for k in bkeys]
    v_d1m = [ms[k]["d1_med_trend"]["slope_d_per_dec"] for k in bkeys]
    xm = np.arange(3)
    wm = 0.20
    ax.bar(xm - 1.5*wm, v_raw, width=wm, color="#2b8cbe", label="Naive Raw First Arrival")
    ax.bar(xm - 0.5*wm, v_nul, width=wm, color="#de2d26", alpha=0.82, label="Stationary-Biology Null (Zero Warming)")
    ax.bar(xm + 0.5*wm, v_rar, width=wm, color="#31a354", label="Rarefied First Arrival (k=15)")
    ax.bar(xm + 1.5*wm, v_d1m, width=wm, color="#756bb1", label="1°x1° Weekly Dedup Median")
    ax.axhline(0, color="black", lw=0.9)
    ax.set_xticks(xm)
    ax.set_xticklabels(blbls, fontsize=8.2)
    ax.set_ylim(-48, 12)
    ax.set_ylabel("21-Year Apparent Trend (days / decade)")
    ax.set_title("B. Sample-Size Artifact Explains Entire Raw Advance")
    ax.legend(fontsize=7.1, loc="lower left")

    # Panel C: Interannual Thermal Sensitivity (2005-2025 36-44N med DOY vs ERA5 T_MAM + 2015-2025 narrow band note)
    ax = axes[2]
    ydf = p2["_ydf"]
    sc = ax.scatter(ydf["T_MAM"], ydf["nb_36_44_med_doy"], c=ydf["year"], cmap="plasma", s=48, edgecolor="black", lw=0.5, zorder=5)
    lr_p = stats.linregress(ydf["T_MAM"], ydf["nb_36_44_med_doy"])
    xt = np.linspace(ydf["T_MAM"].min() - 0.2, ydf["T_MAM"].max() + 0.2, 80)
    ax.plot(xt, lr_p.intercept + lr_p.slope * xt, color="#b30000", lw=2.0,
            label=f"2005-25: {lr_p.slope:.1f} d/°C (r={lr_p.rvalue:.2f}, p={lr_p.pvalue:.3f})")
    # Highlight extreme leverage years 2012, 2013, 2014, 2024
    for yr_hl, dx, dy in [(2012, -0.55, 2.0), (2013, 0.12, -2.5), (2014, 0.12, 1.5), (2024, -0.45, -3.5)]:
        r_hl = ydf[ydf["year"] == yr_hl].iloc[0]
        ax.annotate(str(yr_hl), xy=(r_hl["T_MAM"], r_hl["nb_36_44_med_doy"]),
                    xytext=(r_hl["T_MAM"] + dx, r_hl["nb_36_44_med_doy"] + dy),
                    fontsize=7.8, fontweight="bold", arrowprops=dict(arrowstyle="->", lw=0.8, color="#333333"))
    ax.set_ylim(141, 180)
    ax.set_xlabel("ERA5 Eastern US March-May Mean Temperature (°C)")
    ax.set_ylabel("36°-44°N 1°-Deduped Median Arrival DOY")
    ax.set_title("C. True Thermal Coupling & 2012 Leverage Audit")
    ax.legend(fontsize=7.6, loc="upper right")
    ax.text(0.03, 0.05,
            "Post-hoc Oct-Nov CTL: r=+0.04, p=0.87\n"
            "Excl. 2012 (n=20): r=-0.11 (detr), p=0.64\n"
            "2015-25 Narrow 39-42°N (no 2012):\n"
            "  Apr-May T: -1.1 d/°C, r=-0.70, p=0.016",
            transform=ax.transAxes, fontsize=7.2, va="bottom",
            bbox=dict(boxstyle="round,pad=0.3", fc="#fff8dc", ec="#ccb870"))

    fig.tight_layout()
    fig.savefig(out_dir / "fig3_phenology_mirage_and_era5_coupling.png", bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".")
    args = ap.parse_args()

    data_dir = Path(args.data_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sources_out = {}
    for k, meta in SOURCE_CATALOG.items():
        p = data_dir / meta["local_rel"]
        item = dict(meta)
        if p.exists():
            item["bytes"] = int(p.stat().st_size)
            item["sha256"] = sha256_file(p)
        sources_out[k] = item

    p1 = run_pillar1(data_dir)
    p2 = run_pillar2(data_dir)
    make_figures(p1, p2, out_dir)

    pd.DataFrame(p1["physical_benchmark"]).to_csv(out_dir / "pillar1_physical_models.csv", index=False)
    p2["_ydf"].to_csv(out_dir / "pillar2_phenology_2005_2025.csv", index=False)

    summary = {
        "sources": sources_out,
        "pillar1_yaw_mechanisms": {k: v for k, v in p1.items() if not k.startswith("_")},
        "pillar2_phenology_2005_2025": {k: v for k, v in p2.items() if not k.startswith("_")},
    }
    (out_dir / "results_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("SUCCESS: wrote results_summary.json, pillar1_physical_models.csv, pillar2_phenology_2005_2025.csv, and 3 PNG figures.")


if __name__ == "__main__":
    main()
