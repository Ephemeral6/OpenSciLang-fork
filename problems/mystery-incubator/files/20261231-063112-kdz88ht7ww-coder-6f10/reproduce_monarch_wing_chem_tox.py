#!/usr/bin/env python3
"""
Monarch Butterfly Round 7 Deep Exploration — Deterministic End-to-End Reproduction Script
=======================================================================================
Pillar 1: Two Centuries of Global Wing Evolution (6,599 wild specimens, 1856-2018),
          Museum Confounder Forensics, and Common-Garden Genetic Architecture
          (1,019 reared monarchs + 725 thorax/abdomen dissections; Freedman et al. 2020,
          Zenodo 4110800, CC0-1.0).
Pillar 2: Chemical Ecology of Cardenolide Sequestration — Universal Polarity Filter,
          Puerto Rico Bidirectional Host-Specialization Trade-Off (Freedman et al.,
          Zenodo 6407554, CC0-1.0), Elevated-CO2 Homeostatic Buffering Paradox
          (Decker et al. 2018, Zenodo 4942233, CC0-1.0), and Lipophilicity vs.
          Concentration Separation in Animal Medication (Tao et al. 2016,
          Zenodo 4936167, CC0-1.0).
Pillar 3: Breaking the Macro Pesticide Co-Trending Wall — 4-Life-Stage x 6-Insecticide
          x 2-Route Dose-Response Matrix, Arrested-Ecdysis Fingerprint, AgDRIFT Off-Field
          Drift Inversion (Krishnan et al. 2020/2021, GitHub Niranjana296), and Adult
          Field-Realistic Tolerance vs. High-Dose Flight-Mill Collapse (Zenodo 6344548,
          CC-BY-4.0).

All network downloads use timeout=30 with deterministic SHA-256 verification.
Random seed fixed at 20261231. Zero local paths written to outputs.
"""

import hashlib
import io
import json
import math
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
from scipy import stats
from scipy.optimize import minimize

SEED = 20261231
RNG = np.random.default_rng(SEED)

# Resolve directories relative to script or CLI arguments
SCRIPT_DIR = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get("MONARCH_DATA_DIR", str(SCRIPT_DIR / "_cache")))
OUT_DIR = Path(os.environ.get("MONARCH_OUT_DIR", str(SCRIPT_DIR)))
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

SOURCES = [
    # Pillar 1: Freedman et al. (2020) PNAS — Zenodo 4110800 (CC0-1.0)
    ("z4110800_wing_morpho.zip",
     "https://zenodo.org/api/records/4110800/files/monarch_morphology_primary_analysis.zip/content",
     "https://zenodo.org/records/4110800/files/monarch_morphology_primary_analysis.zip?download=1",
     "CC0-1.0", "Freedman et al. (2020) PNAS global wing morphology & common garden"),
    # Pillar 2A: Freedman et al. — Zenodo 6407554 (CC0-1.0)
    ("z6407554_adult_data.csv",
     "https://zenodo.org/api/records/6407554/files/adult_data.csv/content",
     "https://zenodo.org/records/6407554/files/adult_data.csv?download=1",
     "CC0-1.0", "Freedman et al. common-garden adult metadata"),
    ("z6407554_concatenated_cardenolides.csv",
     "https://zenodo.org/api/records/6407554/files/concatenated_cardenolides.csv/content",
     "https://zenodo.org/records/6407554/files/concatenated_cardenolides.csv?download=1",
     "CC0-1.0", "Freedman et al. 713 HPLC cardenolide profiles (70 peaks)"),
    ("z6407554_tissue_mass.csv",
     "https://zenodo.org/api/records/6407554/files/tissue_mass.csv/content",
     "https://zenodo.org/records/6407554/files/tissue_mass.csv?download=1",
     "CC0-1.0", "Freedman et al. tissue mass table"),
    ("z6407554_marianas_leaf_cardenolides.csv",
     "https://zenodo.org/api/records/6407554/files/marianas_leaf_cardenolides.csv/content",
     "https://zenodo.org/records/6407554/files/marianas_leaf_cardenolides.csv?download=1",
     "CC0-1.0", "Freedman et al. wild Marianas leaf cardenolides"),
    ("z6407554_marianas_wing_cardenolides.csv",
     "https://zenodo.org/api/records/6407554/files/marianas_wing_cardenolides.csv/content",
     "https://zenodo.org/records/6407554/files/marianas_wing_cardenolides.csv?download=1",
     "CC0-1.0", "Freedman et al. wild Marianas wing cardenolides"),
    # Pillar 2B: Decker et al. (2018) Ecol Lett — Zenodo 4942233 (CC0-1.0)
    ("z4942233_wing.morpho.csv",
     "https://zenodo.org/api/records/4942233/files/wing.morpho.csv/content",
     "https://zenodo.org/records/4942233/files/wing.morpho.csv?download=1",
     "CC0-1.0", "Decker et al. (2018) elevated CO2 x milkweed x O.e. x wing morphology"),
    # Pillar 2C: Tao et al. (2016) Proc B — Zenodo 4936167 (CC0-1.0)
    ("z4936167_survival_1.txt",
     "https://zenodo.org/api/records/4936167/files/survival%201.txt/content",
     "https://zenodo.org/records/4936167/files/survival%201.txt?download=1",
     "CC0-1.0", "Tao et al. (2016) medication fitness cost — survival"),
    ("z4936167_selection1.txt",
     "https://zenodo.org/api/records/4936167/files/selection1.txt/content",
     "https://zenodo.org/records/4936167/files/selection1.txt?download=1",
     "CC0-1.0", "Tao et al. (2016) medication fitness cost — longevity & sporeload"),
    # Pillar 3A: Krishnan et al. (2020, 2021) — GitHub Niranjana296 (public research data, no redistribution)
    ("nir1_AcuteEgg_Toxicity.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Monarch-butterfly-life-stage-risks-to-insecticides/master/AcuteEgg_Toxicity.xlsx",
     None, "Public research deposit (Krishnan et al. 2021, doi:10.1002/etc.5016)", "Acute egg topical bioassays"),
    ("nir1_AcutePupa_Toxicity.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Monarch-butterfly-life-stage-risks-to-insecticides/master/AcutePupa_Toxicity.xlsx",
     None, "Public research deposit (Krishnan et al. 2021, doi:10.1002/etc.5016)", "Acute pupa topical bioassays"),
    ("nir1_AcuteAdultTopical_Toxicity.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Monarch-butterfly-life-stage-risks-to-insecticides/master/AcuteAdultTopical_Toxicity.xlsx",
     None, "Public research deposit (Krishnan et al. 2021, doi:10.1002/etc.5016)", "Acute adult topical bioassays"),
    ("nir1_AcuteAdultOral_Toxicity.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Monarch-butterfly-life-stage-risks-to-insecticides/master/AcuteAdultOral_Toxicity.xlsx",
     None, "Public research deposit (Krishnan et al. 2021, doi:10.1002/etc.5016)", "Acute adult oral bioassays"),
    ("nir1_ChronicLarva_Toxicity.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Monarch-butterfly-life-stage-risks-to-insecticides/master/ChronicLarva_Toxicity.xlsx",
     None, "Public research deposit (Krishnan et al. 2021, doi:10.1002/etc.5016)", "Chronic larval dietary bioassays"),
    ("nir2_Cuticular_Mortality.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Assessing-risk-of-insecticides-to-monarch-butterfly-larvae/master/Cuticular_Mortality.xlsx",
     None, "Public research deposit (Krishnan et al. 2020, doi:10.1002/etc.4672)", "Acute larval cuticular bioassays (1st/3rd/5th instar)"),
    ("nir2_Dietary_Mortality.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Assessing-risk-of-insecticides-to-monarch-butterfly-larvae/master/Dietary_Mortality.xlsx",
     None, "Public research deposit (Krishnan et al. 2020, doi:10.1002/etc.4672)", "Acute larval dietary bioassays (2nd/3rd/5th instar)"),
    ("nir2_Cuticular_Risk.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Assessing-risk-of-insecticides-to-monarch-butterfly-larvae/master/Cuticular_Risk.xlsx",
     None, "Public research deposit (Krishnan et al. 2020, doi:10.1002/etc.4672)", "AgDRIFT off-field cuticular larval mortality risk"),
    ("nir2_Dietary_Risk.xlsx",
     "https://raw.githubusercontent.com/Niranjana296/Assessing-risk-of-insecticides-to-monarch-butterfly-larvae/master/Dietary_Risk.xlsx",
     None, "Public research deposit (Krishnan et al. 2020, doi:10.1002/etc.4672)", "AgDRIFT off-field dietary larval mortality risk"),
    # Pillar 3B: Adult Neonicotinoid Tolerance & Flight Mill — Zenodo 6344548 (CC-BY-4.0)
    ("z6344548_AdultNeonicMay2019.csv",
     "https://zenodo.org/api/records/6344548/files/AdultNeonicMay2019.csv/content",
     "https://zenodo.org/records/6344548/files/AdultNeonicMay2019.csv?download=1",
     "CC-BY-4.0", "Adult monarch neonicotinoid tolerance bioassays (n=360)"),
    ("z6344548_AdultFlightMaster.csv",
     "https://zenodo.org/api/records/6344548/files/AdultFlightMaster.csv/content",
     "https://zenodo.org/records/6344548/files/AdultFlightMaster.csv?download=1",
     "CC-BY-4.0", "Adult monarch tethered flight-mill clothianidin bioassays (n=66)"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_data():
    manifest = []
    for fname, url1, url2, lic, desc in SOURCES:
        dest = DATA_DIR / fname
        if not dest.exists():
            urls = [u for u in (url1, url2) if u]
            last_err = None
            for attempt in range(4):
                u = urls[attempt % len(urls)]
                try:
                    req = urllib.request.Request(u, headers={"User-Agent": "OpenSciLang-Research/1.0"})
                    with urllib.request.urlopen(req, timeout=30) as r:
                        data = r.read()
                    dest.write_bytes(data)
                    break
                except Exception as e:
                    last_err = e
                    time.sleep(2)
            if not dest.exists():
                raise RuntimeError(f"Failed to download {fname}: {last_err}")
        manifest.append({
            "file": fname,
            "url": url1,
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "license": lic,
            "description": desc,
        })
    # Extract Freedman 2020 zip
    z_dir = DATA_DIR / "z4110800"
    if not (z_dir / "wings_04.25.20.csv").exists():
        with zipfile.ZipFile(DATA_DIR / "z4110800_wing_morpho.zip") as zf:
            zf.extractall(z_dir)
    return manifest


def ols_freedman_lane(y, X, col_names, perm_cols=None, n_perm=1000, rng=None):
    """OLS with exact t-stats, R2, and Freedman-Lane residual permutations for selected columns."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y, X = y[mask], X[mask]
    n, k = X.shape
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    rss = float(resid @ resid)
    tss = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - rss / tss if tss > 0 else 0.0
    s2 = rss / (n - k)
    xtx_inv = np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(s2 * xtx_inv), 1e-30))
    t_vals = beta / se
    p_vals = 2.0 * stats.t.sf(np.abs(t_vals), n - k)

    out = {"n": int(n), "dof": int(n - k), "r2": float(r2), "terms": {}}
    perm_set = set(perm_cols or [])
    for idx, cname in enumerate(col_names):
        entry = {
            "beta": float(beta[idx]),
            "se": float(se[idx]),
            "t": float(t_vals[idx]),
            "p_ols": float(p_vals[idx]),
        }
        if cname in perm_set:
            # Freedman-Lane: fit reduced model without column idx
            Z = np.delete(X, idx, axis=1)
            bz, _, _, _ = np.linalg.lstsq(Z, y, rcond=None)
            y_hat_z = Z @ bz
            e_z = y - y_hat_z
            # Precompute projection matrices for fast permutation t-stat
            # Residualize x_j on Z: x_perp = x_j - Z (Z^+ x_j)
            x_j = X[:, idx]
            bx, _, _, _ = np.linalg.lstsq(Z, x_j, rcond=None)
            x_perp = x_j - Z @ bx
            denom_x = float(x_perp @ x_perp)
            # Precompute Q_Z orthonormal basis for fast residualization of y*
            Q_z, _ = np.linalg.qr(Z, mode="reduced")
            t_obs = abs(t_vals[idx])
            exceed = 0
            for _ in range(n_perm):
                perm_e = e_z[rng.permutation(n)]
                y_star = y_hat_z + perm_e
                # Orthogonalize y_star wrt Z
                y_perp = y_star - Q_z @ (Q_z.T @ y_star)
                b_star = float(x_perp @ y_perp) / denom_x
                r_star = y_perp - b_star * x_perp
                s2_star = float(r_star @ r_star) / (n - k)
                se_star = math.sqrt(max(s2_star / denom_x, 1e-30))
                if abs(b_star / se_star) >= t_obs - 1e-12:
                    exceed += 1
            entry["p_perm"] = float((exceed + 1) / (n_perm + 1))
        out["terms"][cname] = entry
    return out


def cluster_bootstrap_ols(df, y_col, X_cols, cluster_col, target_cols, n_boot=1000, rng=None):
    """Cluster bootstrap over maternal families to verify genetic contrasts without pseudoreplication."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    sub = df.dropna(subset=[y_col, cluster_col] + X_cols).copy()
    clusters = sub[cluster_col].unique()
    grouped = {c: sub[sub[cluster_col] == c] for c in clusters}
    y_full = sub[y_col].values.astype(float)
    X_full = np.column_stack([np.ones(len(sub))] + [sub[c].values.astype(float) for c in X_cols])
    col_names = ["int"] + X_cols
    idx_map = {c: col_names.index(c) for c in target_cols}
    boots = {c: [] for c in target_cols}
    for _ in range(n_boot):
        draw = rng.choice(clusters, size=len(clusters), replace=True)
        bdf = pd.concat([grouped[c] for c in draw], ignore_index=True)
        yb = bdf[y_col].values.astype(float)
        Xb = np.column_stack([np.ones(len(bdf))] + [bdf[c].values.astype(float) for c in X_cols])
        b, _, _, _ = np.linalg.lstsq(Xb, yb, rcond=None)
        for tc in target_cols:
            boots[tc].append(float(b[idx_map[tc]]))
    res = {}
    for tc in target_cols:
        arr = np.array(boots[tc])
        lo, hi = np.percentile(arr, [2.5, 97.5])
        p_two = 2.0 * min(np.mean(arr <= 0), np.mean(arr >= 0))
        res[tc] = {
            "boot_mean": float(arr.mean()),
            "ci95_lo": float(lo),
            "ci95_hi": float(hi),
            "p_boot": float(max(p_two, 1.0 / (n_boot + 1))),
            "n_clusters": int(len(clusters)),
        }
    return res


def fit_logit_ed50(doses, dead, total, n_boot=500, rng=None):
    """MLE binomial logistic regression on log10(dose) with parametric/binomial bootstrap 95% CI."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    doses = np.asarray(doses, dtype=float)
    dead = np.asarray(dead, dtype=float)
    total = np.asarray(total, dtype=float)
    ctrl_mask = (doses == 0) & (total > 0)
    ctrl_dead = float(dead[ctrl_mask].sum())
    ctrl_n = float(total[ctrl_mask].sum())
    ctrl_mort = ctrl_dead / ctrl_n if ctrl_n > 0 else np.nan

    m = (doses > 0) & (total > 0)
    x = np.log10(doses[m])
    k = dead[m]
    n = total[m]
    n_tot = int(n.sum())
    k_tot = int(k.sum())
    if len(x) < 2 or k_tot == 0 or k_tot == n_tot:
        return {
            "ed50": None, "ci95_lo": None, "ci95_hi": None, "slope": None,
            "n_treated": n_tot, "dead_treated": k_tot, "mort_treated": float(k_tot / max(n_tot, 1)),
            "ctrl_n": int(ctrl_n), "ctrl_dead": int(ctrl_dead),
            "ctrl_mort": None if np.isnan(ctrl_mort) else float(ctrl_mort),
            "min_dose": float(doses[m].min()) if m.any() else None,
            "max_dose": float(doses[m].max()) if m.any() else None,
        }

    def solve(xv, kv, nv):
        def nll(params):
            a, b = params
            z = np.clip(a + b * xv, -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-z))
            p = np.clip(p, 1e-12, 1.0 - 1e-12)
            return -np.sum(kv * np.log(p) + (nv - kv) * np.log(1.0 - p))
        x_med = float(np.median(xv))
        res = minimize(nll, [-2.0 * x_med, 2.0], method="BFGS")
        a, b = res.x
        if not np.isfinite(a) or not np.isfinite(b) or b <= 0.15:
            return np.nan, np.nan
        return float(-a / b), float(b)

    log_ed50, slope = solve(x, k, n)
    if np.isnan(log_ed50):
        return {
            "ed50": None, "ci95_lo": None, "ci95_hi": None, "slope": None,
            "n_treated": n_tot, "dead_treated": k_tot, "mort_treated": float(k_tot / max(n_tot, 1)),
            "ctrl_n": int(ctrl_n), "ctrl_dead": int(ctrl_dead),
            "ctrl_mort": None if np.isnan(ctrl_mort) else float(ctrl_mort),
            "min_dose": float(doses[m].min()), "max_dose": float(doses[m].max()),
        }

    # Parametric bootstrap from fitted probabilities
    p_hat = 1.0 / (1.0 + np.exp(-np.clip((-log_ed50 * slope) + slope * x, -30.0, 30.0)))
    boot_vals = []
    for _ in range(n_boot):
        kb = rng.binomial(n.astype(int), p_hat)
        if kb.sum() == 0 or kb.sum() == n_tot:
            continue
        le, _ = solve(x, kb, n)
        if np.isfinite(le) and abs(le - log_ed50) < 4.0:
            boot_vals.append(le)
    if len(boot_vals) >= 30:
        lo, hi = np.percentile(boot_vals, [2.5, 97.5])
        ci_lo, ci_hi = float(10 ** lo), float(10 ** hi)
    else:
        ci_lo, ci_hi = None, None
    return {
        "ed50": float(10 ** log_ed50),
        "ci95_lo": ci_lo,
        "ci95_hi": ci_hi,
        "slope": float(slope),
        "n_treated": n_tot,
        "dead_treated": k_tot,
        "mort_treated": float(k_tot / max(n_tot, 1)),
        "ctrl_n": int(ctrl_n),
        "ctrl_dead": int(ctrl_dead),
        "ctrl_mort": None if np.isnan(ctrl_mort) else float(ctrl_mort),
        "min_dose": float(doses[m].min()),
        "max_dose": float(doses[m].max()),
    }


# =====================================================================
# PILLAR 1: GLOBAL WING MORPHOLOGY & COMMON-GARDEN GENETIC ARCHITECTURE
# =====================================================================
def run_pillar1():
    print("\n[Pillar 1] Global Wing Morphology & Common-Garden Architecture...")
    zdir = DATA_DIR / "z4110800"
    w = pd.read_csv(zdir / "wings_04.25.20.csv", low_memory=False)
    w["Length"] = w[["LLength", "RLength"]].mean(axis=1)
    w["Width"] = w[["LWidth", "RWidth"]].mean(axis=1)
    w["Area"] = w[["LArea", "RArea"]].mean(axis=1)
    w["AR"] = w["Length"] / w["Width"]
    w["Year"] = pd.to_numeric(w["Collection_Date"].astype(str).str[:4], errors="coerce")
    w["FA_area"] = (w["LArea"] - w["RArea"]).abs() / w["Area"]
    w["FA_len"] = (w["LLength"] - w["RLength"]).abs() / w["Length"]

    ww = w[(w["Wild-Caught?"] == "yes") & w["Sex"].isin(["male", "female"])].copy()
    ww["is_male"] = (ww["Sex"] == "male").astype(float)
    ww["is_ow"] = (ww["overwintering?"] == "yes").astype(float)

    # 1A. Wild global regional summary + controlled century trends
    reg_order = ["North_America", "Pacific_Islands", "Atlantic", "Central_America", "South_America", "Caribbean"]
    wild_rows = []
    for reg in reg_order:
        sub_all = ww[ww["Region"] == reg].dropna(subset=["Area", "AR"])
        sub = sub_all.dropna(subset=["Year", "image_type", "Country/Archipelago"]).copy()
        sub["yr_cen"] = (sub["Year"] - 1950.0) / 100.0
        # Naive trend
        r_naive = ols_freedman_lane(
            sub["Area"].values,
            np.column_stack([np.ones(len(sub)), sub["yr_cen"].values]),
            ["int", "yr_cen"], perm_cols=["yr_cen"], n_perm=1000, rng=RNG
        )
        # Controlled trend (Sex + image_type + Country FE + overwintering for NA)
        cov_list = [np.ones(len(sub)), sub["yr_cen"].values, sub["is_male"].values]
        cov_names = ["int", "yr_cen", "is_male"]
        if reg == "North_America":
            cov_list.append(sub["is_ow"].values)
            cov_names.append("is_ow")
        dums = pd.get_dummies(sub[["image_type", "Country/Archipelago"]], drop_first=True, dtype=float)
        if dums.shape[1] > 0:
            cov_list.append(dums.values)
            cov_names.extend(list(dums.columns))
        X_ctrl = np.column_stack(cov_list)
        r_ctrl_a = ols_freedman_lane(sub["Area"].values, X_ctrl, cov_names, perm_cols=["yr_cen"], n_perm=1000, rng=RNG)
        r_ctrl_ar = ols_freedman_lane(sub["AR"].values, X_ctrl, cov_names, perm_cols=["yr_cen"], n_perm=1000, rng=RNG)
        wild_rows.append({
            "region": reg,
            "n_wild": int(len(sub_all)),
            "n_dated_ctrl": int(len(sub)),
            "year_min": int(sub["Year"].min()),
            "year_max": int(sub["Year"].max()),
            "area_mean_cm2": float(sub_all["Area"].mean()),
            "area_sd_cm2": float(sub_all["Area"].std()),
            "ar_mean": float(sub_all["AR"].mean()),
            "ar_sd": float(sub_all["AR"].std()),
            "fa_area_median": float(sub_all["FA_area"].median()),
            "naive_area_slope_cen": r_naive["terms"]["yr_cen"]["beta"],
            "naive_area_p": r_naive["terms"]["yr_cen"]["p_ols"],
            "ctrl_area_slope_cen": r_ctrl_a["terms"]["yr_cen"]["beta"],
            "ctrl_area_t": r_ctrl_a["terms"]["yr_cen"]["t"],
            "ctrl_area_p_ols": r_ctrl_a["terms"]["yr_cen"]["p_ols"],
            "ctrl_area_p_perm": r_ctrl_a["terms"]["yr_cen"]["p_perm"],
            "ctrl_ar_slope_cen": r_ctrl_ar["terms"]["yr_cen"]["beta"],
            "ctrl_ar_t": r_ctrl_ar["terms"]["yr_cen"]["t"],
            "ctrl_ar_p_ols": r_ctrl_ar["terms"]["yr_cen"]["p_ols"],
            "ctrl_ar_p_perm": r_ctrl_ar["terms"]["yr_cen"]["p_perm"],
        })
    wild_df = pd.DataFrame(wild_rows)
    wild_df.to_csv(OUT_DIR / "wing_global_wild_200yr.csv", index=False)

    # 1B. North America stepwise confounder forensics (naive -> +sex -> +image_type -> +overwintering -> +lat; plus photo-only non-OW ENA & WNA)
    na = ww[ww["Region"] == "North_America"].dropna(subset=["Area", "AR", "Year", "image_type", "lat", "lon"]).copy()
    na["yr_cen"] = (na["Year"] - 1950.0) / 100.0
    na["is_scan"] = (na["image_type"] == "scan").astype(float)
    na["is_satscan"] = (na["image_type"] == "satscan").astype(float)
    na_steps = {}
    for step_name, cols in [
        ("naive", ["yr_cen"]),
        ("plus_sex", ["yr_cen", "is_male"]),
        ("plus_sex_img", ["yr_cen", "is_male", "is_scan", "is_satscan"]),
        ("plus_sex_img_ow", ["yr_cen", "is_male", "is_scan", "is_satscan", "is_ow"]),
        ("plus_sex_img_ow_lat", ["yr_cen", "is_male", "is_scan", "is_satscan", "is_ow", "lat"]),
    ]:
        X = np.column_stack([np.ones(len(na))] + [na[c].values for c in cols])
        pcols = ["yr_cen"] + ([c for c in ["is_ow", "is_scan"] if c in cols])
        na_steps[step_name] = ols_freedman_lane(na["Area"].values, X, ["int"] + cols, perm_cols=pcols, n_perm=1000, rng=RNG)

    # Strict photo-only & non-overwintering sub-audit for ENA vs WNA & Hawaii
    strict_sub = {}
    for label, cond in [
        ("ENA_photo_nonOW", (ww["Region"] == "North_America") & (ww["lon"] > -105) & (ww["lat"] > 28) & (ww["image_type"] == "photo") & (ww["overwintering?"] == "no")),
        ("WNA_photo_nonOW", (ww["Region"] == "North_America") & (ww["lon"] <= -105) & (ww["image_type"] == "photo") & (ww["overwintering?"] == "no")),
        ("Hawaii_photo", (ww["Country/Archipelago"] == "Hawaii") & (ww["image_type"] == "photo")),
        ("Australia_photo", (ww["Country/Archipelago"] == "Australia") & (ww["image_type"] == "photo")),
    ]:
        s = ww[cond].dropna(subset=["Area", "AR", "Year"]).copy()
        s["yr_cen"] = (s["Year"] - 1950.0) / 100.0
        X = np.column_stack([np.ones(len(s)), s["yr_cen"].values, s["is_male"].values])
        strict_sub[label] = {
            "n": int(len(s)), "yr_min": int(s["Year"].min()), "yr_max": int(s["Year"].max()),
            "area": ols_freedman_lane(s["Area"].values, X, ["int", "yr_cen", "is_male"], perm_cols=["yr_cen"], n_perm=1000, rng=RNG),
            "ar": ols_freedman_lane(s["AR"].values, X, ["int", "yr_cen", "is_male"], perm_cols=["yr_cen"], n_perm=1000, rng=RNG),
        }

    # FA comparison: Ancient resident (Caribbean + South America) vs Migratory NA vs Recent Pacific
    fa_na = ww[ww["Region"] == "North_America"]["FA_area"].dropna()
    fa_car = ww[ww["Region"] == "Caribbean"]["FA_area"].dropna()
    fa_pac = ww[ww["Region"] == "Pacific_Islands"]["FA_area"].dropna()
    fa_audit = {
        "NA_med": float(fa_na.median()), "NA_n": int(len(fa_na)),
        "Caribbean_med": float(fa_car.median()), "Caribbean_n": int(len(fa_car)),
        "Pacific_med": float(fa_pac.median()), "Pacific_n": int(len(fa_pac)),
        "mw_CAR_vs_NA_p": float(stats.mannwhitneyu(fa_car, fa_na).pvalue),
        "mw_PAC_vs_NA_p": float(stats.mannwhitneyu(fa_pac, fa_na).pvalue),
    }

    # 1C. Common-garden genetic architecture + thorax/abdomen flight-muscle allocation
    cg = pd.read_csv(zdir / "adult_morphology.csv", low_memory=False)
    ta = pd.read_csv(zdir / "thorax_abdomen_mass.csv", low_memory=False)
    cg["Length"] = cg[["LLength", "RLength"]].mean(axis=1)
    cg["Width"] = cg[["LWidth", "RWidth"]].mean(axis=1)
    cg["Area"] = cg[["LArea", "RArea"]].mean(axis=1)
    cg["AR"] = cg["Length"] / cg["Width"]
    cg["wing_loading"] = cg["emergence_weight"] / cg["Area"]
    cg["FA_area"] = (cg["LArea"] - cg["RArea"]).abs() / cg["Area"]
    cg = cg.merge(ta[["Cat.ID", "thorax", "abdomen", "fresh"]], on="Cat.ID", how="left")
    cg["thorax_ratio"] = cg["thorax"] / (cg["thorax"] + cg["abdomen"])
    cg["is_male"] = (cg["Sex"] == "M").astype(float)
    cg["is_oe"] = cg["infection_status_binomial"].astype(float)
    cg["yr2018"] = (cg["Year"] == 2018).astype(float)

    pops = ["CA", "GU", "HI", "AU", "PR"]  # ENA reference
    cg_clean = cg.dropna(subset=["Area", "AR", "emergence_weight", "wing_loading", "Sex", "Species", "Year", "GH", "is_oe", "Mon.Pop", "maternal_family"]).copy()
    for p in pops:
        cg_clean[f"pop_{p}"] = (cg_clean["Mon.Pop"] == p).astype(float)
    sp_dums = pd.get_dummies(cg_clean["Species"], prefix="sp", drop_first=True, dtype=float)
    gh_dums = pd.get_dummies(cg_clean["GH"], prefix="gh", drop_first=True, dtype=float)
    cg_full = pd.concat([cg_clean, sp_dums, gh_dums], axis=1)
    cov_cols = [f"pop_{p}" for p in pops] + ["is_male", "is_oe", "yr2018"] + list(sp_dums.columns) + list(gh_dums.columns)
    target_cols = [f"pop_{p}" for p in pops] + ["is_oe"]

    cg_models = {}
    cg_table_rows = []
    for trait in ["Area", "AR", "emergence_weight", "wing_loading", "thorax_ratio", "FA_area"]:
        sub = cg_full.dropna(subset=[trait]).copy()
        X = np.column_stack([np.ones(len(sub))] + [sub[c].values for c in cov_cols])
        res = ols_freedman_lane(sub[trait].values, X, ["int"] + cov_cols, perm_cols=target_cols, n_perm=1000, rng=RNG)
        cboot = cluster_bootstrap_ols(sub, trait, cov_cols, "maternal_family", target_cols, n_boot=1000, rng=RNG)
        # Variance partitioning: compare full R2 vs dropping pop block vs dropping species block
        X_nopop = np.column_stack([np.ones(len(sub))] + [sub[c].values for c in cov_cols if not c.startswith("pop_")])
        X_nosp = np.column_stack([np.ones(len(sub))] + [sub[c].values for c in cov_cols if not c.startswith("sp_")])
        r2_full = res["r2"]
        r2_nopop = ols_freedman_lane(sub[trait].values, X_nopop, ["int"] + [c for c in cov_cols if not c.startswith("pop_")])["r2"]
        r2_nosp = ols_freedman_lane(sub[trait].values, X_nosp, ["int"] + [c for c in cov_cols if not c.startswith("sp_")])["r2"]
        cg_models[trait] = {
            "n": res["n"],
            "n_maternal_families": int(sub["maternal_family"].nunique()),
            "r2_full": r2_full,
            "delta_r2_population": float(r2_full - r2_nopop),
            "delta_r2_host_species": float(r2_full - r2_nosp),
            "ena_raw_mean": float(sub[sub["Mon.Pop"] == "ENA"][trait].mean()),
            "terms": {tc: {**res["terms"][tc], **cboot[tc]} for tc in target_cols},
        }
        for tc in target_cols:
            tinfo = res["terms"][tc]
            binfo = cboot[tc]
            cg_table_rows.append({
                "trait": trait, "term": tc, "n": res["n"], "n_families": int(sub["maternal_family"].nunique()),
                "beta": tinfo["beta"], "se": tinfo["se"], "t": tinfo["t"],
                "p_ols": tinfo["p_ols"], "p_perm": tinfo["p_perm"],
                "fam_boot_ci95_lo": binfo["ci95_lo"], "fam_boot_ci95_hi": binfo["ci95_hi"],
                "fam_boot_p": binfo["p_boot"],
                "delta_r2_pop": float(r2_full - r2_nopop),
                "delta_r2_host": float(r2_full - r2_nosp),
            })

    pd.DataFrame(cg_table_rows).to_csv(OUT_DIR / "wing_commongarden_genetics.csv", index=False)

    # Also save raw common-garden population means for plotting
    cg_pop_means = cg_clean.groupby("Mon.Pop").agg(
        n=("Area", "count"), Area=("Area", "mean"), Area_se=("Area", "sem"),
        AR=("AR", "mean"), AR_se=("AR", "sem"),
        mass=("emergence_weight", "mean"), mass_se=("emergence_weight", "sem"),
        loading=("wing_loading", "mean"), loading_se=("wing_loading", "sem"),
        thorax_ratio=("thorax_ratio", "mean"), thorax_se=("thorax_ratio", "sem"),
        n_ta=("thorax_ratio", "count"), oe_rate=("is_oe", "mean"),
    ).reset_index()

    print(f"  Wild n={len(ww)}, NA stepwise R2={na_steps['plus_sex_img_ow_lat']['r2']:.3f}, Pacific ctrl Area={wild_df[wild_df['region']=='Pacific_Islands']['ctrl_area_slope_cen'].values[0]:+.3f}, AR={wild_df[wild_df['region']=='Pacific_Islands']['ctrl_ar_slope_cen'].values[0]:+.4f}")
    print(f"  CG Area n={cg_models['Area']['n']} ({cg_models['Area']['n_maternal_families']} families): PR={cg_models['Area']['terms']['pop_PR']['beta']:+.3f} (fam_p={cg_models['Area']['terms']['pop_PR']['p_boot']:.4f}), HI loading={cg_models['wing_loading']['terms']['pop_HI']['beta']:+.5f} (fam_p={cg_models['wing_loading']['terms']['pop_HI']['p_boot']:.4f})")
    return {
        "wild_regions": wild_rows,
        "na_confounder_steps": na_steps,
        "strict_photo_nonOW": strict_sub,
        "fluctuating_asymmetry": fa_audit,
        "common_garden": cg_models,
        "cg_pop_means": cg_pop_means.to_dict(orient="records"),
        "_plot_data": {"wild_df": wild_df, "cg_pop_means": cg_pop_means, "na_steps": na_steps, "cg_models": cg_models},
    }


# =====================================================================
# PILLAR 2: CHEMICAL ECOLOGY — POLARITY FILTER, PR CROSSOVER, CO2, TAO
# =====================================================================
def run_pillar2():
    print("\n[Pillar 2] Chemical Ecology — Sequestration, CO2 Buffering & Medication...")
    # 2A. Freedman 6407554 exact cardenolide standardization (matching cardenolide_stats.R)
    cc = pd.read_csv(DATA_DIR / "z6407554_concatenated_cardenolides.csv", low_memory=False)
    tm = pd.read_csv(DATA_DIR / "z6407554_tissue_mass.csv", low_memory=False)
    ad = pd.read_csv(DATA_DIR / "z6407554_adult_data.csv", low_memory=False)
    meta_cols = ["Year", "Plate", "Injection", "Sample", "Species", "Tissue", "Position", "Digitoxin"]
    peak_cols = [c for c in cc.columns if c not in meta_cols]
    rts = np.array([float(c) for c in peak_cols])

    # Baseline subtraction using internal-standard-only runs (Tissue == 'Standard')
    std_rows = cc[cc["Tissue"] == "Standard"]
    baseline = std_rows[peak_cols].apply(pd.to_numeric, errors="coerce").fillna(0).mean(axis=0).values
    raw_mat = cc[peak_cols].apply(pd.to_numeric, errors="coerce").fillna(0).values
    adj_mat = np.maximum(raw_mat - baseline[None, :], 0.0)
    cc["Digitoxin"] = pd.to_numeric(cc["Digitoxin"], errors="coerce")
    cc["Sample_str"] = cc["Sample"].astype(str).str.strip()
    tm["Sample_str"] = tm["Sample"].astype(str).str.strip()
    ad["Cat_str"] = ad["Cat.ID"].astype(str).str.strip()

    # Exact standardization: (peak / Digitoxin) * 0.8 * 0.15 / (Mass / 1000) -> mg/g
    cc["peak_sum_adj"] = adj_mat.sum(axis=1)
    cc["mean_rt"] = np.where(cc["peak_sum_adj"] > 0, (adj_mat @ rts) / cc["peak_sum_adj"], np.nan)
    cc["n_peaks"] = (adj_mat > 0).sum(axis=1)

    tm_w = tm[tm["Tissue"] == "Wing"].drop_duplicates("Sample_str")[["Sample_str", "Mass"]]
    tm_l = tm[tm["Tissue"] == "Leaf"].drop_duplicates("Sample_str")[["Sample_str", "Mass"]]

    cc_l = cc[cc["Tissue"] == "Leaf"].merge(tm_l, on="Sample_str", how="inner")
    cc_l["Mass"] = pd.to_numeric(cc_l["Mass"], errors="coerce")
    cc_l = cc_l[(cc_l["Digitoxin"] > 0) & (cc_l["Mass"] > 0)].copy()
    cc_l["card_mg_g"] = (cc_l["peak_sum_adj"] / cc_l["Digitoxin"]) * 0.8 * 0.15 / (cc_l["Mass"] / 1000.0)

    cc_w = cc[cc["Tissue"] == "Wing"].merge(tm_w, on="Sample_str", how="inner").merge(
        ad, left_on="Sample_str", right_on="Cat_str", how="inner", suffixes=("", "_ad")
    )
    cc_w["Mass"] = pd.to_numeric(cc_w["Mass"], errors="coerce")
    cc_w = cc_w[(cc_w["Digitoxin"] > 0) & (cc_w["Mass"] > 0)].copy()
    cc_w["card_mg_g"] = (cc_w["peak_sum_adj"] / cc_w["Digitoxin"]) * 0.8 * 0.15 / (cc_w["Mass"] / 1000.0)
    cc_w["log_card"] = np.log1p(cc_w["card_mg_g"])

    # Species-level Leaf -> Wing polarity filter & sequestration amplification
    sp_order = ["ASCU", "GOPH", "ASYR", "ASPEC", "ASFA", "AINC"]
    leaf_wing_rows = []
    for sp in sp_order:
        sl = cc_l[cc_l["Species"] == sp]
        sw = cc_w[cc_w["Species"] == sp]
        p_rt = stats.mannwhitneyu(sl["mean_rt"].dropna(), sw["mean_rt"].dropna()).pvalue
        p_c = stats.mannwhitneyu(sl["card_mg_g"].dropna(), sw["card_mg_g"].dropna()).pvalue
        # PR vs non-PR within this species
        sw_pr = sw[sw["Mon.Pop"] == "PR"]["card_mg_g"]
        sw_oth = sw[sw["Mon.Pop"] != "PR"]["card_mg_g"]
        p_pr = stats.mannwhitneyu(sw_pr, sw_oth).pvalue
        leaf_wing_rows.append({
            "species": sp,
            "leaf_n": int(len(sl)), "leaf_card_med_mg_g": float(sl["card_mg_g"].median()),
            "leaf_card_mean_mg_g": float(sl["card_mg_g"].mean()), "leaf_rt_med": float(sl["mean_rt"].median()),
            "wing_n": int(len(sw)), "wing_card_med_mg_g": float(sw["card_mg_g"].median()),
            "wing_card_mean_mg_g": float(sw["card_mg_g"].mean()), "wing_rt_med": float(sw["mean_rt"].median()),
            "seq_ratio_med": float(sw["card_mg_g"].median() / max(sl["card_mg_g"].median(), 1e-9)),
            "rt_shift_min": float(sw["mean_rt"].median() - sl["mean_rt"].median()),
            "p_rt_mw": float(p_rt), "p_conc_mw": float(p_c),
            "pr_n": int(len(sw_pr)), "pr_wing_med_mg_g": float(sw_pr.median()),
            "nonpr_n": int(len(sw_oth)), "nonpr_wing_med_mg_g": float(sw_oth.median()),
            "pr_vs_nonpr_ratio": float(sw_pr.median() / max(sw_oth.median(), 1e-9)),
            "pr_vs_nonpr_mw_p": float(p_pr),
        })
    pd.DataFrame(leaf_wing_rows).to_csv(OUT_DIR / "chem_leaf_wing_sequestration.csv", index=False)

    # Formal Puerto Rico x Tropical-vs-Temperate interaction OLS + Freedman-Lane + maternal-family cluster bootstrap
    sub_int = cc_w[cc_w["Species"].isin(["ASCU", "GOPH", "ASYR", "ASPEC"])].dropna(
        subset=["log_card", "Mon.Pop", "Sex", "Year", "OE", "maternal_family"]
    ).copy()
    sub_int["is_PR"] = (sub_int["Mon.Pop"] == "PR").astype(float)
    sub_int["is_temp"] = sub_int["Species"].isin(["ASYR", "ASPEC"]).astype(float)
    sub_int["PR_x_temp"] = sub_int["is_PR"] * sub_int["is_temp"]
    sub_int["is_male"] = (sub_int["Sex"] == "M").astype(float)
    sub_int["is_oe"] = (sub_int["OE"] > 0).astype(float)
    sub_int["yr2018"] = (sub_int["Year"] == 2018).astype(float)
    # Include species indicators (GOPH, ASYR, ASPEC with ASCU ref) — note is_temp is linear comb of ASYR+ASPEC, so include is_GOPH & is_ASPEC separately
    sub_int["is_GOPH"] = (sub_int["Species"] == "GOPH").astype(float)
    sub_int["is_ASPEC"] = (sub_int["Species"] == "ASPEC").astype(float)
    int_cols = ["is_PR", "is_temp", "PR_x_temp", "is_GOPH", "is_ASPEC", "is_male", "is_oe", "yr2018"]
    X_int = np.column_stack([np.ones(len(sub_int))] + [sub_int[c].values for c in int_cols])
    pr_interaction = ols_freedman_lane(
        sub_int["log_card"].values, X_int, ["int"] + int_cols,
        perm_cols=["is_PR", "PR_x_temp"], n_perm=1000, rng=RNG
    )
    pr_int_boot = cluster_bootstrap_ols(
        sub_int, "log_card", int_cols, "maternal_family", ["is_PR", "PR_x_temp"], n_boot=1000, rng=RNG
    )

    # Check non-PR Pacific/AU populations (HI, GU, AU) vs North America (ENA, CA) on same interaction (negative control!)
    sub_pac = sub_int[sub_int["Mon.Pop"] != "PR"].copy()
    sub_pac["is_PAC"] = sub_pac["Mon.Pop"].isin(["HI", "GU", "AU"]).astype(float)
    sub_pac["PAC_x_temp"] = sub_pac["is_PAC"] * sub_pac["is_temp"]
    pac_cols = ["is_PAC", "is_temp", "PAC_x_temp", "is_GOPH", "is_ASPEC", "is_male", "is_oe", "yr2018"]
    X_pac = np.column_stack([np.ones(len(sub_pac))] + [sub_pac[c].values for c in pac_cols])
    pac_control = ols_freedman_lane(
        sub_pac["log_card"].values, X_pac, ["int"] + pac_cols,
        perm_cols=["is_PAC", "PAC_x_temp"], n_perm=1000, rng=RNG
    )

    # 2B. Decker et al. (2018) Elevated CO2 x Milkweed x O.e. x Wing Morphology (Zenodo 4942233)
    co2 = pd.read_csv(DATA_DIR / "z4942233_wing.morpho.csv")
    co2_rows = []
    for sp in ["CUR", "SYR", "SPE", "INC"]:
        s = co2[co2["species"] == sp]
        a, e = s[s["CO2"] == "a"], s[s["CO2"] == "e"]
        pa_c, pe_c = a["plant.total.cards"].dropna(), e["plant.total.cards"].dropna()
        ba_c, be_c = a["butterfly.total.cards"].dropna(), e["butterfly.total.cards"].dropna()
        # Paired plant-butterfly correlation within species
        pair = s.dropna(subset=["plant.total.cards", "butterfly.total.cards"])
        rho_pb, p_pb = stats.spearmanr(pair["plant.total.cards"], pair["butterfly.total.cards"])
        # Inoculated sporeload
        si = s[s["parasite.treatment"] == "INOC"]
        sai, sei = si[si["CO2"] == "a"], si[si["CO2"] == "e"]
        co2_rows.append({
            "species": sp, "n_amb": int(len(a)), "n_elev": int(len(e)),
            "plant_card_amb": float(pa_c.mean()), "plant_card_elev": float(pe_c.mean()),
            "plant_card_pct_chg": float((pe_c.mean() - pa_c.mean()) / max(pa_c.mean(), 1e-9) * 100.0),
            "plant_card_mw_p": float(stats.mannwhitneyu(pa_c, pe_c).pvalue),
            "bf_card_amb": float(ba_c.mean()), "bf_card_elev": float(be_c.mean()),
            "bf_card_pct_chg": float((be_c.mean() - ba_c.mean()) / max(ba_c.mean(), 1e-9) * 100.0),
            "bf_card_mw_p": float(stats.mannwhitneyu(ba_c, be_c).pvalue),
            "plant_pol_amb": float(a["plant.polarity"].mean()), "bf_pol_amb": float(a["butterfly.polarity"].mean()),
            "n_paired": int(len(pair)), "paired_rho": float(rho_pb), "paired_p": float(p_pb),
            "inoc_n_amb": int(len(sai)), "inoc_n_elev": int(len(sei)),
            "inf_rate_amb": float((sai["infection"] == "INF").mean()),
            "inf_rate_elev": float((sei["infection"] == "INF").mean()),
            "spore_med_amb": float(sai["sporeload"].median()), "spore_med_elev": float(sei["sporeload"].median()),
            "spore_mw_p": float(stats.mannwhitneyu(sai["sporeload"].dropna(), sei["sporeload"].dropna()).pvalue),
        })
    pd.DataFrame(co2_rows).to_csv(OUT_DIR / "chem_co2_buffering.csv", index=False)

    # Decker wing traits OLS (replicating O.e. wing density / mass + eCO2 aspect ratio)
    co2_c = co2.dropna(subset=["l.wing.area", "l.wing.loading", "l.wing.density", "l.wing.aspect.ratio", "butterfly.mass", "sex"]).copy()
    co2_c["is_eCO2"] = (co2_c["CO2"] == "e").astype(float)
    co2_c["is_inf"] = (co2_c["infection"] == "INF").astype(float)
    co2_c["is_clr"] = (co2_c["infection"] == "CLR").astype(float)
    co2_c["is_male"] = (co2_c["sex"] == "M").astype(float)
    spd = pd.get_dummies(co2_c["species"], prefix="sp", drop_first=True, dtype=float)
    X_d = np.column_stack([np.ones(len(co2_c)), co2_c["is_eCO2"], co2_c["is_inf"], co2_c["is_clr"], co2_c["is_male"], spd.values])
    d_cols = ["int", "is_eCO2", "is_inf", "is_clr", "is_male"] + list(spd.columns)
    decker_wings = {}
    for tr in ["l.wing.density", "butterfly.mass", "l.wing.loading", "l.wing.aspect.ratio", "l.wing.area"]:
        decker_wings[tr] = ols_freedman_lane(co2_c[tr].values, X_d, d_cols, perm_cols=["is_eCO2", "is_inf", "is_clr"], n_perm=1000, rng=RNG)

    # 2C. Tao et al. (2016) Concentration vs Lipophilicity (Nonpolarity) Separation (Zenodo 4936167)
    s1 = pd.read_csv(DATA_DIR / "z4936167_survival_1.txt", sep="\t").dropna().copy()
    sel = pd.read_csv(DATA_DIR / "z4936167_selection1.txt", sep="\t").dropna(
        subset=["Parasite", "Cardenolide", "Longevity", "Nonpolarity"]
    ).copy()

    tao_surv = {}
    for pval, lbl in [(0, "uninfected"), (1, "infected")]:
        sub = s1[s1["Parasite"] == pval]
        rc, pc = stats.pointbiserialr(sub["Cardenolide"], sub["Survival"])
        rn, pn = stats.pointbiserialr(sub["Nonpolarity"], sub["Survival"])
        tao_surv[lbl] = {
            "n": int(len(sub)), "surv_rate": float(sub["Survival"].mean()),
            "card_r": float(rc), "card_p": float(pc),
            "nonpol_r": float(rn), "nonpol_p": float(pn),
        }
    # Joint OLS/linear-prob with Parasite x Cardenolide & Parasite x Nonpolarity on Longevity & Sporeload
    sel["NP_c"] = sel["Nonpolarity"] - sel["Nonpolarity"].mean()
    sel["C_c"] = sel["Cardenolide"] - sel["Cardenolide"].mean()
    sel["P_x_NP"] = sel["Parasite"] * sel["NP_c"]
    sel["P_x_C"] = sel["Parasite"] * sel["C_c"]
    X_sel = np.column_stack([np.ones(len(sel)), sel["Parasite"], sel["NP_c"], sel["P_x_NP"], sel["C_c"], sel["P_x_C"]])
    tao_long_ols = ols_freedman_lane(
        sel["Longevity"].values, X_sel, ["int", "Parasite", "NP_c", "P_x_NP", "C_c", "P_x_C"],
        perm_cols=["Parasite", "NP_c", "P_x_NP", "C_c", "P_x_C"], n_perm=1000, rng=RNG
    )
    sel_inf = sel[sel["Parasite"] == 1].dropna(subset=["Spore"]).copy()
    X_sp = np.column_stack([np.ones(len(sel_inf)), sel_inf["Nonpolarity"], sel_inf["Cardenolide"]])
    tao_spore_ols = ols_freedman_lane(
        sel_inf["Spore"].values, X_sp, ["int", "Nonpolarity", "Cardenolide"],
        perm_cols=["Nonpolarity", "Cardenolide"], n_perm=1000, rng=RNG
    )
    # Stratified longevity correlations for clarity
    sel_u = sel[sel["Parasite"] == 0]
    tao_strat = {
        "uninf_n": int(len(sel_u)), "uninf_long_mean": float(sel_u["Longevity"].mean()),
        "uninf_nonpol_r": float(stats.pearsonr(sel_u["Nonpolarity"], sel_u["Longevity"])[0]),
        "uninf_nonpol_p": float(stats.pearsonr(sel_u["Nonpolarity"], sel_u["Longevity"])[1]),
        "inf_n": int(len(sel_inf)), "inf_long_mean": float(sel_inf["Longevity"].mean()),
        "inf_nonpol_r": float(stats.pearsonr(sel_inf["Nonpolarity"], sel_inf["Longevity"])[0]),
        "inf_nonpol_p": float(stats.pearsonr(sel_inf["Nonpolarity"], sel_inf["Longevity"])[1]),
        "inf_spore_nonpol_r": float(stats.pearsonr(sel_inf["Nonpolarity"], sel_inf["Spore"])[0]),
        "inf_spore_nonpol_p": float(stats.pearsonr(sel_inf["Nonpolarity"], sel_inf["Spore"])[1]),
        "inf_spore_card_r": float(stats.pearsonr(sel_inf["Cardenolide"], sel_inf["Spore"])[0]),
        "inf_spore_card_p": float(stats.pearsonr(sel_inf["Cardenolide"], sel_inf["Spore"])[1]),
    }

    print(f"  PR x Temp interaction: beta={pr_interaction['terms']['PR_x_temp']['beta']:+.3f} (t={pr_interaction['terms']['PR_x_temp']['t']:+.2f}, p_perm={pr_interaction['terms']['PR_x_temp']['p_perm']:.4f}, fam_boot_p={pr_int_boot['PR_x_temp']['p_boot']:.4f})")
    print(f"  PAC neg-control interaction: beta={pac_control['terms']['PAC_x_temp']['beta']:+.3f} (p_perm={pac_control['terms']['PAC_x_temp']['p_perm']:.4f})")
    print(f"  Decker CUR CO2: plant {co2_rows[0]['plant_card_amb']:.2f}->{co2_rows[0]['plant_card_elev']:.2f} (p={co2_rows[0]['plant_card_mw_p']:.4g}) vs bf {co2_rows[0]['bf_card_amb']:.2f}->{co2_rows[0]['bf_card_elev']:.2f} (p={co2_rows[0]['bf_card_mw_p']:.4g})")
    print(f"  Tao P x Nonpolarity: beta={tao_long_ols['terms']['P_x_NP']['beta']:+.2f} d (p_perm={tao_long_ols['terms']['P_x_NP']['p_perm']:.4f}); Spore vs Nonpol r={tao_strat['inf_spore_nonpol_r']:+.3f} (p={tao_strat['inf_spore_nonpol_p']:.4g})")

    return {
        "leaf_wing_species": leaf_wing_rows,
        "pr_host_interaction": {**pr_interaction, "family_cluster_boot": pr_int_boot},
        "pacific_host_neg_control": pac_control,
        "co2_buffering": co2_rows,
        "decker_wing_replication": decker_wings,
        "tao_survival": tao_surv,
        "tao_longevity_interaction": tao_long_ols,
        "tao_spore_ols": tao_spore_ols,
        "tao_stratified": tao_strat,
        "_plot_data": {
            "leaf_wing_df": pd.DataFrame(leaf_wing_rows),
            "cc_w": cc_w, "co2_df": pd.DataFrame(co2_rows), "sel": sel, "s1": s1,
        },
    }


# =====================================================================
# PILLAR 3: MULTI-LIFE-STAGE INSECTICIDE TOXICOLOGY & FLIGHT COLLAPSE
# =====================================================================
def run_pillar3():
    print("\n[Pillar 3] Multi-Stage x Multi-Class Insecticide Toxicology & Flight Mill...")
    chems = ["CTR", "BCF", "CDN", "IMI", "TMX", "CFS"]
    chem_meta = {
        "CTR": ("Chlorantraniliprole", "Anthranilic diamide"),
        "BCF": ("Beta-cyfluthrin", "Pyrethroid"),
        "CDN": ("Clothianidin", "Neonicotinoid"),
        "IMI": ("Imidacloprid", "Neonicotinoid"),
        "TMX": ("Thiamethoxam", "Neonicotinoid"),
        "CFS": ("Chlorpyrifos", "Organophosphate"),
    }

    # 3A. Acute Larval Cuticular (Instars 1, 3, 5; ug/g body weight)
    cm = pd.read_excel(DATA_DIR / "nir2_Cuticular_Mortality.xlsx", sheet_name="Cuticular_Mortality")
    # 3B. Acute Larval Dietary (Instars 2, 3, 5; ug/g leaf = ppm)
    dm = pd.read_excel(DATA_DIR / "nir2_Dietary_Mortality.xlsx", sheet_name="Dietary_Mortality")
    dm["Total_treated"] = dm["Total_Dead"] + dm["Total_Alive"]
    # 3C. Chronic Larval Dietary (Nominal_ug/g = ppm)
    cl = pd.read_excel(DATA_DIR / "nir1_ChronicLarva_Toxicity.xlsx", sheet_name="Chronic_larva")
    cl["dead_larva"] = (cl["Status_larva"].astype(str).str.lower() == "dead").astype(int)
    cl["not_eclosed"] = (cl["Adult_eclosed"] != 1).astype(int)
    # 3D. Egg Topical (ug/egg), Pupa Topical (ug/pupa), Adult Topical (ug/g), Adult Oral (ng/adult)
    eg = pd.read_excel(DATA_DIR / "nir1_AcuteEgg_Toxicity.xlsx", sheet_name="Egg_Tox")
    eg["dead"] = (1 - pd.to_numeric(eg["Emerged"], errors="coerce")).fillna(1).astype(int)
    pu = pd.read_excel(DATA_DIR / "nir1_AcutePupa_Toxicity.xlsx", sheet_name="Pupa_Tox")
    pu["dead"] = (pu["Status_eclosion"].astype(str).str.lower() != "yes").astype(int)
    at = pd.read_excel(DATA_DIR / "nir1_AcuteAdultTopical_Toxicity.xlsx", sheet_name="Adult_Topical")
    at["dead"] = (at["Status"].astype(str).str.lower() != "alive").astype(int)
    at["ug_g"] = pd.to_numeric(at["ug/adult"], errors="coerce") / (pd.to_numeric(at["Weight_mg"], errors="coerce") / 1000.0)
    ao = pd.read_excel(DATA_DIR / "nir1_AcuteAdultOral_Toxicity.xlsx", sheet_name="Adult_Oral")
    ao["dead"] = (ao["Status"].astype(str).str.lower() != "alive").astype(int)

    matrix_rows = []
    stage_summary = {}
    for ch in chems:
        cname, moa = chem_meta[ch]
        rec = {"code": ch, "name": cname, "class": moa}
        # Cuticular instars 1, 3, 5
        for inst in [1, 3, 5]:
            sub = cm[(cm["Insecticide"] == ch) & (cm["Instar"] == inst)]
            fit = fit_logit_ed50(sub["Dose_ugg"].values, sub["Total_Dead"].values, sub["Total_treated"].values, n_boot=500, rng=RNG)
            rec[f"cut_I{inst}_ld50_ugg"] = fit["ed50"]
            rec[f"cut_I{inst}_ci_lo"] = fit["ci95_lo"]
            rec[f"cut_I{inst}_ci_hi"] = fit["ci95_hi"]
            rec[f"cut_I{inst}_n"] = fit["n_treated"] + fit["ctrl_n"]
        # Dietary instars 2, 3, 5
        for inst in [2, 3, 5]:
            sub = dm[(dm["Insecticide"] == ch) & (dm["Instar"] == inst)]
            fit = fit_logit_ed50(sub["concentration_ugg"].values, sub["Total_Dead"].values, sub["Total_treated"].values, n_boot=500, rng=RNG)
            rec[f"diet_I{inst}_lc50_ppm"] = fit["ed50"]
            rec[f"diet_I{inst}_ci_lo"] = fit["ci95_lo"]
            rec[f"diet_I{inst}_ci_hi"] = fit["ci95_hi"]
            rec[f"diet_I{inst}_n"] = fit["n_treated"] + fit["ctrl_n"]
        # Chronic larva (5 chemicals; BCF not in ChronicLarva)
        sub_cl = cl[cl["Treatment"] == ch]
        if len(sub_cl) > 0:
            agg = sub_cl.groupby("Nominal_ng/g").agg(n=("dead_larva", "count"), dead=("dead_larva", "sum"), not_ec=("not_eclosed", "sum")).reset_index()
            f_l = fit_logit_ed50(agg["Nominal_ng/g"].values / 1000.0, agg["dead"].values, agg["n"].values, n_boot=500, rng=RNG)
            f_e = fit_logit_ed50(agg["Nominal_ng/g"].values / 1000.0, agg["not_ec"].values, agg["n"].values, n_boot=500, rng=RNG)
            rec["chronic_larva_lc50_ppm"] = f_l["ed50"]
            rec["chronic_larva_ci_lo"] = f_l["ci95_lo"]
            rec["chronic_larva_ci_hi"] = f_l["ci95_hi"]
            rec["chronic_eclosion_ec50_ppm"] = f_e["ed50"]
            rec["chronic_n"] = int(len(sub_cl))
            rec["chronic_vs_acuteI2_ratio"] = float(rec["diet_I2_lc50_ppm"] / f_l["ed50"]) if (rec["diet_I2_lc50_ppm"] and f_l["ed50"]) else None
        else:
            rec["chronic_larva_lc50_ppm"] = None
            rec["chronic_larva_ci_lo"] = None
            rec["chronic_larva_ci_hi"] = None
            rec["chronic_eclosion_ec50_ppm"] = None
            rec["chronic_n"] = 0
            rec["chronic_vs_acuteI2_ratio"] = None
        # Egg topical
        sub_eg = eg[eg["Treatment"] == ch]
        agg_eg = sub_eg.groupby("ug/egg").agg(n=("dead", "count"), dead=("dead", "sum")).reset_index()
        f_eg = fit_logit_ed50(agg_eg["ug/egg"].values, agg_eg["dead"].values, agg_eg["n"].values, n_boot=500, rng=RNG)
        rec["egg_ld50_ug_egg"] = f_eg["ed50"]
        rec["egg_mort"] = float(sub_eg["dead"].mean())
        rec["egg_n"] = int(len(sub_eg))
        # Pupa topical
        sub_pu = pu[pu["Treatment"] == ch]
        rec["pupa_n"] = int(len(sub_pu))
        rec["pupa_max_ug"] = float(sub_pu["Pupa_ug"].max())
        rec["pupa_mort"] = float(sub_pu["dead"].mean())
        agg_pu = sub_pu.groupby("Pupa_ug").agg(n=("dead", "count"), dead=("dead", "sum")).reset_index()
        f_pu = fit_logit_ed50(agg_pu["Pupa_ug"].values, agg_pu["dead"].values, agg_pu["n"].values, n_boot=500, rng=RNG)
        rec["pupa_ld50_ug"] = f_pu["ed50"]
        # Adult topical
        sub_at = at[at["Treatment"] == ch]
        f_at = fit_logit_ed50(sub_at["ug_g"].values, sub_at["dead"].values, np.ones(len(sub_at)), n_boot=500, rng=RNG)
        rec["adult_top_n"] = int(len(sub_at))
        rec["adult_top_max_ugg"] = float(sub_at["ug_g"].max())
        rec["adult_top_mort"] = float(sub_at["dead"].mean())
        rec["adult_top_ld50_ugg"] = f_at["ed50"]
        rec["adult_top_ci_lo"] = f_at["ci95_lo"]
        rec["adult_top_ci_hi"] = f_at["ci95_hi"]
        # Ontogenetic tolerance ratio: Adult LD50 (or >max_dose lower bound) / 1st-instar cuticular LD50
        ad_val = f_at["ed50"] if f_at["ed50"] is not None else float(sub_at["ug_g"].max())
        rec["ontogenetic_adult_vs_I1_ratio"] = float(ad_val / rec["cut_I1_ld50_ugg"]) if rec["cut_I1_ld50_ugg"] else None
        rec["ontogenetic_is_lower_bound"] = bool(f_at["ed50"] is None)

        matrix_rows.append(rec)
        stage_summary[ch] = rec

    pd.DataFrame(matrix_rows).to_csv(OUT_DIR / "tox_multistage_matrix.csv", index=False)

    # Solvent control mortality audit across stages
    solvent_controls = {
        "egg_acetone": {"n": int((eg["Treatment"] == "Acetone").sum()), "mort": float(eg[eg["Treatment"] == "Acetone"]["dead"].mean())},
        "pupa_acetone": {"n": int((pu["Treatment"] == "Acetone").sum()), "mort": float(pu[pu["Treatment"] == "Acetone"]["dead"].mean())},
        "adult_topical_acetone": {"n": int((at["Treatment"] == "Acetone").sum()), "mort": float(at[at["Treatment"] == "Acetone"]["dead"].mean())},
        "adult_topical_dmf": {"n": int((at["Treatment"] == "DMF").sum()), "mort": float(at[at["Treatment"] == "DMF"]["dead"].mean())},
        "adult_oral_acetone": {"n": int((ao["Treatment"] == "Acetone").sum()), "mort": float(ao[ao["Treatment"] == "Acetone"]["dead"].mean())},
        "larva_cuticular_ctrl_mean_mort": float(cm[cm["Dose_ugg"] == 0]["Total_Dead"].sum() / cm[cm["Dose_ugg"] == 0]["Total_treated"].sum()),
        "larva_dietary_ctrl_mean_mort": float(dm[dm["concentration_ugg"] == 0]["Total_Dead"].sum() / dm[dm["concentration_ugg"] == 0]["Total_treated"].sum()),
        "chronic_larva_ctrl_mort": float(cl[cl["Nominal_ng/g"] == 0]["dead_larva"].mean()),
    }

    # Pupa Fisher exact: CTR+BCF (n=103) vs Neonics+CFS (n=80)
    pu_cb = pu[pu["Treatment"].isin(["CTR", "BCF"])]
    pu_nc = pu[pu["Treatment"].isin(["CDN", "IMI", "TMX", "CFS"])]
    pupa_fisher_p = float(stats.fisher_exact([
        [int(pu_cb["dead"].sum()), int((1 - pu_cb["dead"]).sum())],
        [int(pu_nc["dead"].sum()), int((1 - pu_nc["dead"]).sum())],
    ])[1])

    # Arrested ecdysis (molting failure) class fingerprint in Chronic Larva (treated dose > 0 only, excluding controls!)
    cl_pos = cl[(cl["Nominal_ng/g"] > 0) & cl["Arrested_ecdysis"].isin(["Yes", "No"])].copy()
    ae_by_chem = {}
    for ch in ["CDN", "IMI", "TMX", "CTR", "CFS"]:
        s = cl_pos[cl_pos["Treatment"] == ch]
        yes = int((s["Arrested_ecdysis"] == "Yes").sum())
        tot = int(len(s))
        ae_by_chem[ch] = {"yes": yes, "n_scored": tot, "rate": float(yes / max(tot, 1))}
    neo_ae = cl_pos[cl_pos["Treatment"].isin(["CDN", "IMI", "TMX"])]
    non_ae = cl_pos[cl_pos["Treatment"].isin(["CTR", "CFS"])]
    neo_yes, neo_no = int((neo_ae["Arrested_ecdysis"] == "Yes").sum()), int((neo_ae["Arrested_ecdysis"] == "No").sum())
    non_yes, non_no = int((non_ae["Arrested_ecdysis"] == "Yes").sum()), int((non_ae["Arrested_ecdysis"] == "No").sum())
    ae_or, ae_p = stats.fisher_exact([[neo_yes, neo_no], [non_yes, non_no]])
    # Also check control arrested ecdysis rate (negative control!)
    cl_ctrl_ae = cl[(cl["Nominal_ng/g"] == 0) & cl["Arrested_ecdysis"].isin(["Yes", "No"])]
    ae_audit = {
        "by_chem": ae_by_chem,
        "neonic_yes": neo_yes, "neonic_n": neo_yes + neo_no, "neonic_rate": float(neo_yes / (neo_yes + neo_no)),
        "non_neonic_yes": non_yes, "non_neonic_n": non_yes + non_no, "non_neonic_rate": float(non_yes / (non_yes + non_no)),
        "fisher_or": float(ae_or), "fisher_p": float(ae_p),
        "ctrl_yes": int((cl_ctrl_ae["Arrested_ecdysis"] == "Yes").sum()),
        "ctrl_n": int(len(cl_ctrl_ae)),
    }

    # 3E. AgDRIFT Off-Field Drift Risk (50th & 90th percentile at 0, 15, 30, 60 m)
    ag_rows = []
    for route, fn in [("Dietary", "nir2_Dietary_Risk.xlsx"), ("Cuticular", "nir2_Cuticular_Risk.xlsx")]:
        for pct in ["50th percentile", "90th percentile"]:
            df_r = pd.read_excel(DATA_DIR / fn, sheet_name=pct)
            piv = df_r[df_r["Distance"].isin([0, 15, 30, 60])].pivot_table(
                index="Insecticide", columns="Distance", values="Mortality", aggfunc="mean"
            )
            for ch in piv.index:
                ag_rows.append({
                    "route": route, "percentile": pct, "insecticide": ch,
                    "mort_0m": float(piv.loc[ch, 0]), "mort_15m": float(piv.loc[ch, 15]),
                    "mort_30m": float(piv.loc[ch, 30]), "mort_60m": float(piv.loc[ch, 60]),
                })
    ag_df = pd.DataFrame(ag_rows)
    ag_df.to_csv(OUT_DIR / "tox_agdrift_risk.csv", index=False)

    # 3F. Zenodo 6344548 Adult Cage Tolerance (n=360) vs Tethered Flight Mill Collapse (n=66)
    dn = pd.read_csv(DATA_DIR / "z6344548_AdultNeonicMay2019.csv")
    cage_audit = {}
    for neo in ["CL", "IM"]:
        s = dn[dn["Neonic"] == neo]
        # Survival Fisher: 0 vs max conc
        s0 = s[s["Conc"] == 0].dropna(subset=["SurvivedRX"])
        smax = s[s["Conc"] == s["Conc"].max()].dropna(subset=["SurvivedRX"])
        p_surv = float(stats.fisher_exact([
            [int(s0["SurvivedRX"].sum()), int((1 - s0["SurvivedRX"]).sum())],
            [int(smax["SurvivedRX"].sum()), int((1 - smax["SurvivedRX"]).sum())],
        ])[1])
        tp = s.dropna(subset=["TimePostRX"])
        fl = s.dropna(subset=["Flying"])
        eg_s = s.dropna(subset=["Eggs"])
        fd = s.dropna(subset=["AverageAmount"])
        cage_audit[neo] = {
            "n_total": int(len(s)), "max_conc_ppb": float(s["Conc"].max()),
            "surv_0ppb": float(s0["SurvivedRX"].mean()), "surv_max_ppb": float(smax["SurvivedRX"].mean()),
            "surv_fisher_p": p_surv,
            "longevity_n": int(len(tp)), "longevity_rho": float(stats.spearmanr(tp["Conc"], tp["TimePostRX"])[0]),
            "longevity_p": float(stats.spearmanr(tp["Conc"], tp["TimePostRX"])[1]),
            "feeding_rho": float(stats.spearmanr(fd["Conc"], fd["AverageAmount"])[0]),
            "feeding_p": float(stats.spearmanr(fd["Conc"], fd["AverageAmount"])[1]),
            "cage_flying_rho": float(stats.spearmanr(fl["Conc"], fl["Flying"])[0]),
            "cage_flying_p": float(stats.spearmanr(fl["Conc"], fl["Flying"])[1]),
            "eggs_n": int(len(eg_s)), "eggs_0ppb_mean": float(eg_s[eg_s["Conc"] == 0]["Eggs"].mean()),
            "eggs_max_mean": float(eg_s[eg_s["Conc"] == eg_s["Conc"].max()]["Eggs"].mean()),
            "eggs_rho": float(stats.spearmanr(eg_s["Conc"], eg_s["Eggs"])[0]),
            "eggs_p": float(stats.spearmanr(eg_s["Conc"], eg_s["Eggs"])[1]),
        }

    df_fl = pd.read_csv(DATA_DIR / "z6344548_AdultFlightMaster.csv")
    df_fl["Dist_ITT"] = df_fl["DistanceKM"].fillna(0.0)
    flight_groups = {}
    for g in ["Ctrl", "CL1", "CL5"]:
        sub = df_fl[df_fl["Neonic"] == g]
        flyers = sub[sub["Flown"] == 1]
        flight_groups[g] = {
            "n": int(len(sub)), "conc_ppm": float(sub["Conc"].iloc[0]),
            "surv_n": int(sub["Survived"].sum()), "surv_rate": float(sub["Survived"].mean()),
            "flown_n": int(sub["Flown"].sum()), "flown_rate": float(sub["Flown"].mean()),
            "dist_itt_mean_km": float(sub["Dist_ITT"].mean()),
            "dist_itt_med_km": float(sub["Dist_ITT"].median()),
            "dist_flyers_mean_km": float(flyers["DistanceKM"].mean()),
            "dist_flyers_med_km": float(flyers["DistanceKM"].median()),
            "speed_flyers_mean_ms": float(flyers["AVGSpeed"].mean()),
            "time_flyers_mean_s": float(flyers["TimeFlown"].mean()),
        }
    flight_tests = {}
    g0 = df_fl[df_fl["Neonic"] == "Ctrl"]
    for g in ["CL1", "CL5"]:
        gg = df_fl[df_fl["Neonic"] == g]
        p_surv = float(stats.fisher_exact([[int(g0["Survived"].sum()), int(len(g0) - g0["Survived"].sum())],
                                           [int(gg["Survived"].sum()), int(len(gg) - gg["Survived"].sum())]])[1])
        p_flown = float(stats.fisher_exact([[int(g0["Flown"].sum()), int(len(g0) - g0["Flown"].sum())],
                                            [int(gg["Flown"].sum()), int(len(gg) - gg["Flown"].sum())]])[1])
        p_itt = float(stats.mannwhitneyu(g0["Dist_ITT"], gg["Dist_ITT"]).pvalue)
        p_fly = float(stats.mannwhitneyu(g0["DistanceKM"].dropna(), gg["DistanceKM"].dropna()).pvalue)
        p_spd = float(stats.mannwhitneyu(g0["AVGSpeed"].dropna(), gg["AVGSpeed"].dropna()).pvalue)
        # 1,000 permutation test on ITT mean distance difference
        comb = np.concatenate([g0["Dist_ITT"].values, gg["Dist_ITT"].values])
        n0 = len(g0)
        obs_diff = abs(g0["Dist_ITT"].mean() - gg["Dist_ITT"].mean())
        exc = sum(1 for _ in range(1000)
                  if abs(comb[RNG.permutation(len(comb))][:n0].mean() - comb.mean()) * len(comb) / (len(comb) - n0) >= obs_diff - 1e-12)
        flight_tests[f"Ctrl_vs_{g}"] = {
            "surv_fisher_p": p_surv, "flown_fisher_p": p_flown,
            "dist_itt_mw_p": p_itt, "dist_itt_perm_p": float((exc + 1) / 1001),
            "dist_flyers_mw_p": p_fly, "speed_flyers_mw_p": p_spd,
        }

    total_bioassays = int(len(eg) + cm["Total_treated"].sum() + dm["Total_treated"].sum() + len(cl) + len(pu) + len(at) + len(ao) + len(dn) + len(df_fl))
    print(f"  Total experimental individuals audited: {total_bioassays}")
    print(f"  Chronic Larva LC50 (ppm): CTR={stage_summary['CTR']['chronic_larva_lc50_ppm']:.5f}, CDN={stage_summary['CDN']['chronic_larva_lc50_ppm']:.4f}, IMI={stage_summary['IMI']['chronic_larva_lc50_ppm']:.4f}, TMX={stage_summary['TMX']['chronic_larva_lc50_ppm']:.3f}, CFS={stage_summary['CFS']['chronic_larva_lc50_ppm']:.3f}")
    print(f"  Arrested ecdysis (treated): Neonics={ae_audit['neonic_rate']*100:.1f}% vs Non-neonics={ae_audit['non_neonic_rate']*100:.1f}% (OR={ae_or:.2f}, p={ae_p:.3g})")
    print(f"  Flight mill Ctrl vs CL5: flown {flight_groups['Ctrl']['flown_rate']*100:.1f}% -> {flight_groups['CL5']['flown_rate']*100:.1f}% (p={flight_tests['Ctrl_vs_CL5']['flown_fisher_p']:.3g}), dist ITT med {flight_groups['Ctrl']['dist_itt_med_km']:.2f} -> {flight_groups['CL5']['dist_itt_med_km']:.2f} km")

    return {
        "total_individuals_audited": total_bioassays,
        "stage_matrix": matrix_rows,
        "solvent_controls": solvent_controls,
        "pupa_cb_vs_neonic_cfs_fisher_p": pupa_fisher_p,
        "arrested_ecdysis_audit": ae_audit,
        "agdrift_summary": ag_rows,
        "adult_cage_tolerance": cage_audit,
        "adult_flight_mill": {"groups": flight_groups, "tests": flight_tests},
        "_plot_data": {"stage_summary": stage_summary, "ag_df": ag_df, "ae_audit": ae_audit, "df_fl": df_fl},
    }


# =====================================================================
# PUBLICATION-GRADE FIGURES (3 MULTI-PANEL PNGs, ~150-220 KB EACH)
# =====================================================================
def make_figures(p1, p2, p3):
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
        "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
    })

    # --- FIGURE 1: Pillar 1 Wing Evolution & Common-Garden Genetic Architecture ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), dpi=160)

    # Panel A: Wild 200-yr Area vs AR across 6 global regions + controlled century slopes
    ax = axes[0]
    wdf = p1["_plot_data"]["wild_df"]
    colors_reg = ["#1f77b4", "#ff7f0e", "#2ca02c", "#9467bd", "#d62728", "#8c564b"]
    labels_short = {"North_America": "N. America\n(Migratory)", "Pacific_Islands": "Pacific Is.\n(Recent)",
                    "Atlantic": "Atlantic\n(Recent)", "Central_America": "Central Am.",
                    "South_America": "S. America\n(Ancient)", "Caribbean": "Caribbean\n(Ancient)"}
    for i, r in wdf.iterrows():
        ax.errorbar(r["area_mean_cm2"], r["ar_mean"],
                    xerr=r["area_sd_cm2"] / np.sqrt(r["n_wild"]) * 1.96,
                    yerr=r["ar_sd"] / np.sqrt(r["n_wild"]) * 1.96,
                    fmt="o", ms=8, color=colors_reg[i], capsize=3, zorder=4)
        dx, dy = (0.04, 0.004) if r["region"] != "Pacific_Islands" else (-0.28, 0.007)
        if r["region"] == "Atlantic":
            dx, dy = (0.05, 0.005)
        elif r["region"] == "Caribbean":
            dx, dy = (0.05, -0.012)
        elif r["region"] == "South_America":
            dx, dy = (0.05, 0.004)
        ax.annotate(f"{labels_short[r['region']]}\n(n={int(r['n_wild'])})",
                    (r["area_mean_cm2"], r["ar_mean"]),
                    xytext=(r["area_mean_cm2"] + dx, r["ar_mean"] + dy),
                    fontsize=7.2, color=colors_reg[i], fontweight="bold")
    ax.set_xlabel("Wild Forewing Area (cm², mean ± 95% CI)")
    ax.set_ylabel("Forewing Aspect Ratio (L/W)")
    ax.set_title("A. 6,599 Wild Specimens (1856–2018):\nTwo-Regime Migration-Loss Syndrome")
    ax.set_xlim(6.9, 9.05)
    ax.set_ylim(1.875, 2.008)
    ax.grid(alpha=0.25)

    # Panel B: Common-Garden Genetic Contrasts (Area vs Wing Loading, controlling host/sex/OE)
    ax = axes[1]
    cg_m = p1["_plot_data"]["cg_pop_means"].set_index("Mon.Pop").loc[["ENA", "CA", "GU", "HI", "AU", "PR"]]
    pop_cols = {"ENA": "#1f77b4", "CA": "#17becf", "GU": "#ff7f0e", "HI": "#e377c2", "AU": "#2ca02c", "PR": "#d62728"}
    for pop, row in cg_m.iterrows():
        ax.errorbar(row["Area"], row["loading"] * 1000,
                    xerr=row["Area_se"] * 1.96, yerr=row["loading_se"] * 1000 * 1.96,
                    fmt="s", ms=8, color=pop_cols[pop], capsize=3, zorder=4)
        off = {"ENA": (0.04, -0.5), "CA": (-0.28, 0.35), "GU": (0.05, 0.25),
               "HI": (0.05, -0.25), "AU": (0.05, -0.45), "PR": (0.05, 0.25)}[pop]
        ax.annotate(f"{pop} (n={int(row['n'])})", (row["Area"], row["loading"] * 1000),
                    xytext=(row["Area"] + off[0], row["loading"] * 1000 + off[1]),
                    fontsize=7.8, fontweight="bold", color=pop_cols[pop])
    ax.axhline(cg_m.loc["ENA", "loading"] * 1000, ls="--", color="#1f77b4", alpha=0.4, lw=1)
    ax.set_xlabel("Common-Garden Forewing Area (cm²)")
    ax.set_ylabel("Wing Loading (mg / cm²)")
    ax.set_title("B. Common-Garden Genetics (n=1,019):\nPR Dwarfing vs. HI/GU Loading Decoupling")
    ax.set_xlim(7.45, 9.35)
    ax.set_ylim(62.5, 73.2)
    ax.grid(alpha=0.25)

    # Panel C: North America Museum Confounder Audit + Pacific Shrinkage + O.e. Thorax Cost
    ax = axes[2]
    na_s = p1["_plot_data"]["na_steps"]
    bars_lbl = ["NA Naive\n(Year only)", "NA +Sex\n+ImgType", "NA +Sex+Img\n+OW+Lat", "Pacific Ctrl\n(1863–2018)", "Caribbean\nCtrl"]
    vals = [
        na_s["naive"]["terms"]["yr_cen"]["beta"],
        na_s["plus_sex_img"]["terms"]["yr_cen"]["beta"],
        na_s["plus_sex_img_ow_lat"]["terms"]["yr_cen"]["beta"],
        wdf[wdf["region"] == "Pacific_Islands"]["ctrl_area_slope_cen"].values[0],
        wdf[wdf["region"] == "Caribbean"]["ctrl_area_slope_cen"].values[0],
    ]
    errs = [
        na_s["naive"]["terms"]["yr_cen"]["se"] * 1.96,
        na_s["plus_sex_img"]["terms"]["yr_cen"]["se"] * 1.96,
        na_s["plus_sex_img_ow_lat"]["terms"]["yr_cen"]["se"] * 1.96,
        abs(vals[3] / wdf[wdf["region"] == "Pacific_Islands"]["ctrl_area_t"].values[0]) * 1.96,
        abs(vals[4] / wdf[wdf["region"] == "Caribbean"]["ctrl_area_t"].values[0]) * 1.96,
    ]
    bcols = ["#aec7e8", "#6baed6", "#1f77b4", "#ff7f0e", "#d62728"]
    x = np.arange(len(bars_lbl))
    ax.bar(x, vals, yerr=errs, color=bcols, capsize=3, alpha=0.9, edgecolor="black", lw=0.6)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(bars_lbl, fontsize=7.3)
    ax.set_ylabel("Century Wing-Area Slope (cm² / 100 yr)")
    ax.set_title("C. Museum Bias Deconfounding &\nPost-Colonization Island Shrinkage")
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig1_wing_evolution_commongarden.png", dpi=160)
    plt.close(fig)

    # --- FIGURE 2: Pillar 2 Chemical Ecology (Polarity Filter, PR Crossover, CO2 & Medication) ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), dpi=160)

    # Panel A: Puerto Rico Bidirectional Host-Specialization Crossover (z6407554)
    ax = axes[0]
    lw = p2["_plot_data"]["leaf_wing_df"]
    x = np.arange(len(lw))
    wbar = 0.36
    ax.bar(x - wbar / 2, lw["nonpr_wing_med_mg_g"], width=wbar, label="Global (ENA/CA/HI/GU/AU)", color="#1f77b4", edgecolor="black", lw=0.5)
    ax.bar(x + wbar / 2, lw["pr_wing_med_mg_g"], width=wbar, label="Puerto Rico (PR)", color="#d62728", edgecolor="black", lw=0.5)
    for i, r in lw.iterrows():
        sig = "***" if r["pr_vs_nonpr_mw_p"] < 0.001 else ("**" if r["pr_vs_nonpr_mw_p"] < 0.01 else "ns")
        top = max(r["nonpr_wing_med_mg_g"], r["pr_wing_med_mg_g"]) + 0.6
        ax.text(i, top, f"{r['pr_vs_nonpr_ratio']:.2f}×\n({sig})", ha="center", va="bottom", fontsize=7.0, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(["ASCU\n(Trop)", "GOPH\n(Trop)", "ASYR\n(Temp)", "ASPEC\n(Temp)", "ASFA\n(Low)", "AINC\n(Low)"], fontsize=7.5)
    ax.set_ylabel("Median Wing Cardenolide (mg / g)")
    pr_p = p2["pr_host_interaction"]["terms"]["PR_x_temp"]["p_perm"]
    ax.set_title(f"A. PR Bidirectional Sequestration Flip\n(n=440 Wings; Interaction p_perm={pr_p:.3f})")
    ax.set_ylim(0, max(lw["pr_wing_med_mg_g"].max(), lw["nonpr_wing_med_mg_g"].max()) * 1.25)
    ax.legend(frameon=False, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    # Panel B: Elevated CO2 Homeostatic Buffering Paradox (Decker 2018, z4942233)
    ax = axes[1]
    cdf = p2["_plot_data"]["co2_df"]
    x = np.arange(len(cdf))
    pl_plot = np.clip(cdf["plant_card_pct_chg"].values, -95, 95)
    bf_plot = np.clip(cdf["bf_card_pct_chg"].values, -95, 95)
    ax.bar(x - wbar / 2, pl_plot, width=wbar, label="Milkweed Leaf Δ%", color="#2ca02c", edgecolor="black", lw=0.5)
    ax.bar(x + wbar / 2, bf_plot, width=wbar, label="Monarch Wing Δ%", color="#ff7f0e", edgecolor="black", lw=0.5)
    ax.axhline(0, color="black", lw=0.8)
    for i, r in cdf.iterrows():
        p_pl = "***" if r["plant_card_mw_p"] < 0.001 else ("*" if r["plant_card_mw_p"] < 0.05 else "ns")
        p_bf = "*" if r["bf_card_mw_p"] < 0.05 else "ns"
        yv1 = pl_plot[i]
        yv2 = bf_plot[i]
        if r["plant_card_pct_chg"] > 95:
            ax.text(i - wbar / 2, 55, f"+{r['plant_card_pct_chg']:.0f}%\n(ns)", ha="center", va="center", fontsize=6.8, color="white", fontweight="bold")
        else:
            ax.text(i - wbar / 2, yv1 + (5 if yv1 >= 0 else -12), p_pl, ha="center", fontsize=7.5, fontweight="bold", color="#1b7837")
        ax.text(i + wbar / 2, yv2 + (5 if yv2 >= 0 else -12), p_bf, ha="center", fontsize=7.5, fontweight="bold", color="#d95f02")
    ax.set_xticks(x)
    ax.set_xticklabels(["A. curassavica\n(High Card)", "A. syriaca\n(Med)", "A. speciosa\n(Low-Med)", "A. incarnata\n(Ultra-Low)"], fontsize=7.4)
    ax.set_ylabel("Elevated vs. Ambient CO₂ Change (%)")
    ax.set_title("B. Elevated CO₂ Buffering Paradox\n(Leaf Drops −52% to −69%, Wing Buffered)")
    ax.set_ylim(-95, 118)
    ax.legend(frameon=False, loc="upper left")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Tao 2016 Lipophilicity (Nonpolarity) State-Dependent Longevity Crossover
    ax = axes[2]
    sel = p2["_plot_data"]["sel"]
    for pval, lbl, col, mk in [(0, "Uninfected (r=−0.29, p=0.041)", "#1f77b4", "o"),
                               (1, "O.e.-Infected (r=+0.20, p=0.106)", "#d62728", "^")]:
        sub = sel[sel["Parasite"] == pval]
        ax.scatter(sub["Nonpolarity"], sub["Longevity"], alpha=0.55, s=28, color=col, marker=mk, label=lbl)
        sl, ic = np.polyfit(sub["Nonpolarity"], sub["Longevity"], 1)
        xs = np.linspace(sub["Nonpolarity"].min(), sub["Nonpolarity"].max(), 50)
        ax.plot(xs, sl * xs + ic, color=col, lw=2.0)
    ax.set_xlabel("Host Cardenolide Lipophilicity (Nonpolarity)")
    ax.set_ylabel("Adult Monarch Longevity (days)")
    tao_p = p2["tao_longevity_interaction"]["terms"]["P_x_NP"]["p_perm"]
    ax.set_title(f"C. Medication Crossover (Tao 2016, n=117):\nParasite×Nonpolarity p_perm={tao_p:.3f}")
    ax.legend(frameon=False, loc="upper right")
    ax.grid(alpha=0.25)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig2_chemical_ecology_sequestration_co2.png", dpi=160)
    plt.close(fig)

    # --- FIGURE 3: Pillar 3 Multi-Stage Toxicology, AgDRIFT Inversion & Flight Collapse ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), dpi=160)

    # Panel A: Log10 Toxicity Spectrum Across Life Stages (Chronic Larva, Acute Larva I1/I2, Adult Topical)
    ax = axes[0]
    ss = p3["_plot_data"]["stage_summary"]
    ch_ord = ["CTR", "BCF", "CDN", "IMI", "TMX", "CFS"]
    y_pos = np.arange(len(ch_ord))
    for i, ch in enumerate(ch_ord):
        r = ss[ch]
        if r["chronic_larva_lc50_ppm"] is not None:
            ax.scatter(r["chronic_larva_lc50_ppm"], i - 0.18, color="#d62728", s=55, marker="D",
                       label="Chronic Larva LC50 (ppm leaf)" if i == 0 else "", zorder=5)
        if r["cut_I1_ld50_ugg"] is not None:
            ax.scatter(r["cut_I1_ld50_ugg"], i, color="#ff7f0e", s=55, marker="o",
                       label="1st-Instar Cuticular LD50 (µg/g)" if i == 0 else "", zorder=5)
        if r["adult_top_ld50_ugg"] is not None:
            ax.scatter(r["adult_top_ld50_ugg"], i + 0.18, color="#1f77b4", s=55, marker="s",
                       label="Adult Topical LD50 (µg/g)" if i == 0 else "", zorder=5)
        else:
            # Plot lower bound arrow (> max tested dose)
            ax.scatter(r["adult_top_max_ugg"], i + 0.18, color="#1f77b4", s=55, marker=">",
                       facecolors="none", edgecolors="#1f77b4", lw=1.5,
                       label="Adult LD50 > Max Tested (>)" if ch == "CDN" else "", zorder=5)
    ax.set_xscale("log")
    ax.set_xlim(3e-4, 3e2)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(["CTR\n(Diamide)", "BCF\n(Pyrethroid)", "CDN\n(Neonic)", "IMI\n(Neonic)", "TMX\n(Neonic)", "CFS\n(OP)"], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Median Lethal Dose / Conc. (µg/g, log scale; left = MORE lethal)")
    tot_n = p3["total_individuals_audited"]
    ax.set_title(f"A. 10,000× Chemistry & Life-Stage\nToxicity Inversion (n={tot_n:,})")
    ax.legend(frameon=False, loc="lower left", fontsize=6.8)
    ax.grid(True, which="both", alpha=0.22)

    # Panel B: AgDRIFT 60 m Downwind Larval Mortality (50th pct) + Arrested Ecdysis Inset Info
    ax = axes[1]
    ag = p3["_plot_data"]["ag_df"]
    ag50 = ag[ag["percentile"] == "50th percentile"]
    ag_chems = ["CTR", "BCF", "CFS", "IMI", "TMX"]
    x = np.arange(len(ag_chems))
    diet60 = [ag50[(ag50["route"] == "Dietary") & (ag50["insecticide"] == c)]["mort_60m"].values[0] for c in ag_chems]
    cut60 = [ag50[(ag50["route"] == "Cuticular") & (ag50["insecticide"] == c)]["mort_60m"].values[0] for c in ag_chems]
    ax.bar(x - 0.19, diet60, width=0.38, label="Dietary Drift @ 60 m", color="#d62728", edgecolor="black", lw=0.5)
    ax.bar(x + 0.19, cut60, width=0.38, label="Cuticular Drift @ 60 m", color="#ff7f0e", edgecolor="black", lw=0.5)
    for i, (d, c) in enumerate(zip(diet60, cut60)):
        ax.text(i - 0.19, d + 1.2, f"{d:.1f}%", ha="center", fontsize=6.9, fontweight="bold")
        ax.text(i + 0.19, c + 1.2, f"{c:.1f}%", ha="center", fontsize=6.9, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(["CTR\n(Diam)", "BCF\n(Pyret)", "CFS\n(OP)", "IMI\n(Neonic)", "TMX\n(Neonic)"], fontsize=7.6)
    ax.set_ylabel("Predicted Larval Mortality at 60 m (%)")
    ax.set_title("B. AgDRIFT 60 m Off-Field Risk Inversion\n(CTR/BCF 25–250× Higher than Neonics)")
    ax.set_ylim(0, 68)
    ax.legend(frameon=False, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    # Panel C: Adult Tethered Flight Mill Collapse (Zenodo 6344548, n=66)
    ax = axes[2]
    df_fl = p3["_plot_data"]["df_fl"]
    groups = ["Ctrl", "CL1", "CL5"]
    g_lbls = ["Control\n(0 ppb, n=25)", "Clothianidin\n1,000 ppb (n=19)", "Clothianidin\n5,000 ppb (n=22)"]
    data_dist = [df_fl[df_fl["Neonic"] == g]["Dist_ITT"].values for g in groups]
    bp = ax.boxplot(data_dist, positions=[0, 1, 2], widths=0.45, patch_artist=True,
                    medianprops=dict(color="black", lw=2), showfliers=False)
    for patch, col in zip(bp["boxes"], ["#2ca02c", "#ff7f0e", "#d62728"]):
        patch.set_facecolor(col)
        patch.set_alpha(0.65)
    for idx, vals in enumerate(data_dist):
        jit = RNG.normal(0, 0.06, size=len(vals))
        ax.scatter(np.full(len(vals), idx) + jit, vals, color="black", s=16, alpha=0.55, zorder=4)
    ax.text(1, 5.2, "Flew: 52.6%\n(p=0.044)", ha="center", fontsize=7.5, color="#b35900", fontweight="bold")
    ax.text(2, 5.2, "Flew: 18.2%\n(p=7.3e-6)", ha="center", fontsize=7.5, color="#a50f15", fontweight="bold")
    ax.text(0, 5.2, "Flew: 84.0%", ha="center", fontsize=7.5, color="#1b7837", fontweight="bold")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(g_lbls, fontsize=7.5)
    ax.set_ylabel("Flight-Mill Distance (km, Intent-to-Treat)")
    ax.set_title("C. High-Dose Clothianidin Flight Collapse\n(Note: 0–531 ppb Cage Surv = 94–100%)")
    ax.set_ylim(-0.2, 6.2)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(OUT_DIR / "fig3_insecticide_multistage_flight.png", dpi=160)
    plt.close(fig)
    print("  Saved all 3 publication-grade figures.")


def strip_private(obj):
    if isinstance(obj, dict):
        return {k: strip_private(v) for k, v in obj.items() if not str(k).startswith("_")}
    if isinstance(obj, list):
        return [strip_private(v) for v in obj]
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    return obj


def main():
    print("Starting Monarch Round 7 deterministic three-pillar analysis...")
    manifest = ensure_data()
    p1 = run_pillar1()
    p2 = run_pillar2()
    p3 = run_pillar3()
    make_figures(p1, p2, p3)

    summary = {
        "seed": SEED,
        "sources": manifest,
        "pillar1_wing_evolution": strip_private(p1),
        "pillar2_chemical_ecology": strip_private(p2),
        "pillar3_insecticide_toxicology": strip_private(p3),
    }
    (OUT_DIR / "results_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\nDONE! Wrote results_summary.json, 6 CSVs, and 3 PNGs.")


if __name__ == "__main__":
    main()
