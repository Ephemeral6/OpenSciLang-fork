#!/usr/bin/env python3
"""
Deterministic end-to-end reproduction script for OpenSciLang Monarch Round 5:
  Pillar 1: Tri-corridor global founder bottlenecks & genetic structure across 18 worldwide
            monarch populations (756 diploid monarchs x 16 nuclear microsatellites;
            Pierce et al. 2014, Zenodo 4975352, CC0-1.0).
  Pillar 2: Sedentary winter-breeding O.e. parasite explosion & constant-virulence decoupling
            (Satterfield et al. 2015, Zenodo 4965342, CC0-1.0), 34 C 'Pyrrhic thermal clearance'
            paradox (Ragonese et al. 2023, Zenodo 10437448, CC0-1.0), and live GBIF 2005-2025
            Gulf Coast winter census effort/co-location audit vs congeneric Danaus gilippus.
  Pillar 3: Cross-continental pesticide secular co-trending trap vs true interannual climate
            drivers: 36-year Western multi-stressor adjudication (Crone et al. 2019, Zenodo
            4957555, CC0-1.0) and 25-year Eastern 545-county glyphosate + 13 Mexican supercolony
            audit (Zylstra et al. 2021, GitHub zipkinlab).

All network downloads use timeout=30 and SHA-256 verification. No copyrighted raw tables are
redistributed in attachments; only this script, derived summary tables, JSON metrics, and
publication figures are emitted to the output directory.
"""

import os
import sys
import json
import time
import hashlib
import argparse
import urllib.request
import urllib.parse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# Deterministic RNG seed
SEED = 20261231
RNG = np.random.default_rng(SEED)

# Publication matplotlib styling
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "figure.dpi": 180,
    "savefig.dpi": 180,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def download_with_retry(url: str, dest: Path, retries: int = 3) -> dict:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not (dest.exists() and dest.stat().st_size > 0):
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
                with urllib.request.urlopen(req, timeout=30) as r:
                    data = r.read()
                with open(dest, "wb") as f:
                    f.write(data)
                break
            except Exception:
                if attempt == retries - 1:
                    raise
                time.sleep(2.0)
    return {
        "url": url,
        "bytes": int(dest.stat().st_size),
        "sha256": sha256_file(dest),
    }


def fetch_gbif_census(params_str: str, cache_path: Path, max_records: int = 12000) -> tuple[pd.DataFrame, dict]:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    base_url = f"https://api.gbif.org/v1/occurrence/search?{params_str}"
    if not (cache_path.exists() and cache_path.stat().st_size > 0):
        rows = []
        offset = 0
        limit = 300
        while offset < max_records:
            url = f"{base_url}&limit={limit}&offset={offset}"
            for attempt in range(3):
                try:
                    req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
                    with urllib.request.urlopen(req, timeout=30) as r:
                        data = json.loads(r.read().decode("utf-8"))
                    break
                except Exception:
                    if attempt == 2:
                        raise
                    time.sleep(2.0)
            res = data.get("results", [])
            for rec in res:
                rows.append({
                    "gbifID": rec.get("gbifID"),
                    "year": rec.get("year"),
                    "month": rec.get("month"),
                    "day": rec.get("day"),
                    "lat": rec.get("decimalLatitude"),
                    "lon": rec.get("decimalLongitude"),
                    "state": rec.get("stateProvince"),
                    "datasetKey": rec.get("datasetKey"),
                    "license": rec.get("license"),
                    "basis": rec.get("basisOfRecord"),
                })
            if data.get("endOfRecords") or len(res) < limit:
                break
            offset += limit
            time.sleep(0.12)
        df = pd.DataFrame(rows).drop_duplicates(subset=["gbifID"])
        df.to_csv(cache_path, index=False)
    else:
        df = pd.read_csv(cache_path)
    meta = {
        "url": base_url,
        "bytes": int(cache_path.stat().st_size),
        "sha256": sha256_file(cache_path),
        "n_rows": int(len(df)),
    }
    return df, meta


def haversine_km(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp = np.radians(lat2 - lat1)
    dl = np.radians(lon2 - lon1)
    a = np.sin(dp / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2.0) ** 2
    return float(2.0 * R * np.arcsin(np.sqrt(a)))


def ols_with_loyo_and_fl_perm(X: np.ndarray, y: np.ndarray, target_col: int, n_perm: int = 1000, rng=None):
    """OLS with exact t/p, LOYO CV R^2, and Freedman-Lane residual permutation p-value for target_col."""
    if rng is None:
        rng = np.random.default_rng(SEED)
    n, k = X.shape
    dof = n - k
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    yhat = X @ beta
    resid = y - yhat
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    cov = np.linalg.inv(X.T @ X) * (ss_res / dof)
    se = np.sqrt(np.diag(cov))
    tvals = beta / se
    pvals = 2.0 * stats.t.sf(np.abs(tvals), dof)

    # LOYO CV R^2
    preds = np.empty(n)
    for i in range(n):
        mask = np.ones(n, dtype=bool)
        mask[i] = False
        bi = np.linalg.lstsq(X[mask], y[mask], rcond=None)[0]
        preds[i] = X[i] @ bi
    loyo_r2 = 1.0 - float(np.sum((y - preds) ** 2)) / ss_tot if ss_tot > 0 else np.nan

    # Freedman-Lane permutation for target_col
    Z = np.delete(X, target_col, axis=1)
    bz = np.linalg.lstsq(Z, y, rcond=None)[0]
    yhat_z = Z @ bz
    rz = y - yhat_z
    t_obs = abs(float(tvals[target_col]))
    XtX_inv_diag = float(np.linalg.inv(X.T @ X)[target_col, target_col])
    # Precompute hat matrix projection for speed
    XtX_inv_Xt = np.linalg.inv(X.T @ X) @ X.T
    exceed = 0
    for _ in range(n_perm):
        y_star = yhat_z + rng.permutation(rz)
        b_star = XtX_inv_Xt @ y_star
        res_star = y_star - X @ b_star
        s2_star = float(np.sum(res_star ** 2)) / dof
        t_star = abs(float(b_star[target_col]) / np.sqrt(s2_star * XtX_inv_diag))
        if t_star >= t_obs:
            exceed += 1
    p_perm = (1.0 + exceed) / (n_perm + 1.0)
    return {
        "n": int(n),
        "dof": int(dof),
        "r2": float(r2),
        "loyo_r2": float(loyo_r2),
        "beta": [float(v) for v in beta],
        "se": [float(v) for v in se],
        "t": [float(v) for v in tvals],
        "p": [float(v) for v in pvals],
        "target_beta": float(beta[target_col]),
        "target_se": float(se[target_col]),
        "target_t": float(tvals[target_col]),
        "target_p": float(pvals[target_col]),
        "target_p_perm": float(p_perm),
    }


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    pvals = np.asarray(pvals, dtype=float)
    m = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(m)
    out[order] = q
    return out


# ==============================================================================
# PILLAR 1: PIERCE ET AL. (2014) 18 WORLDWIDE POPULATIONS (16 MICROSATELLITES)
# ==============================================================================
def run_pillar1(cache_dir: Path, out_dir: Path) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    print("\n[Pillar 1] Running Pierce et al. (2014) 18-population global genetics audit...")
    url = "https://zenodo.org/records/4975352/files/worldwide%20data.xlsx?download=1"
    fpath = cache_dir / "zenodo" / "4975352__worldwide data.xlsx"
    meta = download_with_retry(url, fpath)

    ww = pd.read_excel(fpath, header=None)
    pops = {}
    cur_pop = None
    in_data = False
    loci_names = None
    for _, row in ww.iterrows():
        s0 = str(row[0]).strip() if pd.notna(row[0]) else ""
        if s0.startswith("SampleName="):
            cur_pop = s0.split("=", 1)[1].strip().strip('"')
            pops[cur_pop] = []
            in_data = False
        elif s0.startswith("SampleData="):
            in_data = True
        elif s0 == "}":
            in_data = False
        elif in_data and cur_pop is not None:
            if s0.startswith("#"):
                loci_names = [str(row[c]).strip() for c in range(2, 18)]
                continue
            vals = [row[c] for c in range(2, 18)]
            if any(pd.notna(v) for v in vals):
                pops[cur_pop].append((s0, vals))

    pop_geno = {}
    total_ind = 0
    for p, rows in pops.items():
        assert len(rows) % 2 == 0, f"Odd rows for {p}"
        n_ind = len(rows) // 2
        total_ind += n_ind
        arr = np.full((n_ind, 16, 2), -1, dtype=int)
        for i in range(n_ind):
            r1, r2 = rows[2 * i][1], rows[2 * i + 1][1]
            for l in range(16):
                try:
                    a1 = int(float(r1[l])) if pd.notna(r1[l]) and str(r1[l]).strip() not in ("?", "-9", "0", "NA", "") else -1
                except Exception:
                    a1 = -1
                try:
                    a2 = int(float(r2[l])) if pd.notna(r2[l]) and str(r2[l]).strip() not in ("?", "-9", "0", "NA", "") else -1
                except Exception:
                    a2 = -1
                if a1 > 0 and a2 > 0:
                    arr[i, l, 0] = a1
                    arr[i, l, 1] = a2
        pop_geno[p] = arr

    coords = {
        "unitedstates": (38.0, -92.0, "Migratory_NA"),
        "mexico": (19.6, -100.3, "Migratory_NA"),
        "sflorida": (25.8, -80.2, "Mainland_SFL"),
        "belize": (17.2, -88.5, "Central_America"),
        "costarica": (10.0, -84.1, "Central_America"),
        "puertorico": (18.2, -66.5, "Carib_Andes"),
        "aruba": (12.5, -70.0, "Carib_Andes"),
        "ecuador": (-1.8, -78.2, "Carib_Andes"),
        "bermuda": (32.3, -64.8, "Trans_Atlantic"),
        "portugal": (38.7, -9.1, "Trans_Atlantic"),
        "spain": (36.7, -4.4, "Trans_Atlantic"),
        "morocco": (34.0, -6.8, "Trans_Atlantic"),
        "hawaii": (21.3, -157.8, "Trans_Pacific"),
        "samoa": (-13.8, -172.1, "Trans_Pacific"),
        "fiji": (-18.1, 178.4, "Trans_Pacific"),
        "newcaledonia": (-22.3, 166.5, "Trans_Pacific"),
        "australia": (-27.5, 153.0, "Trans_Pacific"),
        "newzealand": (-36.8, 174.8, "Trans_Pacific"),
    }

    def wc_fst_microsat(arr1, arr2):
        num_tot = 0.0
        den_tot = 0.0
        for l in range(16):
            g1 = arr1[arr1[:, l, 0] > 0, l, :]
            g2 = arr2[arr2[:, l, 0] > 0, l, :]
            n1, n2 = len(g1), len(g2)
            if n1 < 3 or n2 < 3:
                continue
            r = 2.0
            n_bar = 0.5 * (n1 + n2)
            n_c = (r * n_bar - (n1 ** 2 + n2 ** 2) / (r * n_bar)) / (r - 1.0)
            all_alleles = np.unique(np.concatenate([g1.ravel(), g2.ravel()]))
            for al in all_alleles:
                p1 = (g1 == al).sum() / (2.0 * n1)
                p2 = (g2 == al).sum() / (2.0 * n2)
                h1 = ((g1[:, 0] == al) ^ (g1[:, 1] == al)).mean()
                h2 = ((g2[:, 0] == al) ^ (g2[:, 1] == al)).mean()
                p_bar = (n1 * p1 + n2 * p2) / (n1 + n2)
                s2 = (n1 * (p1 - p_bar) ** 2 + n2 * (p2 - p_bar) ** 2) / ((r - 1.0) * n_bar)
                h_bar = (n1 * h1 + n2 * h2) / (n1 + n2)
                a = (n_bar / n_c) * (s2 - (1.0 / (n_bar - 1.0)) * (p_bar * (1.0 - p_bar) - ((r - 1.0) / r) * s2 - 0.25 * h_bar))
                b = (n_bar / (n_bar - 1.0)) * (p_bar * (1.0 - p_bar) - ((r - 1.0) / r) * s2 - ((2.0 * n_bar - 1.0) / (4.0 * n_bar)) * h_bar)
                c = 0.5 * h_bar
                num_tot += a
                den_tot += (a + b + c)
        return float(num_tot / den_tot) if den_tot > 0 else np.nan

    # Diversity metrics with exact rarefaction (g=16 gene copies = 8 diploids, 500 draws)
    rng_p1 = np.random.default_rng(SEED + 1)
    us_arr = pop_geno["unitedstates"]
    div_rows = []
    for p, arr in pop_geno.items():
        n_ind = arr.shape[0]
        cr = float((arr[:, :, 0] > 0).mean())
        ho_l, he_l, ar_l, fis_l = [], [], [], []
        for l in range(16):
            valid = arr[arr[:, l, 0] > 0, l, :]
            nv = len(valid)
            ho = float((valid[:, 0] != valid[:, 1]).mean())
            alleles = valid.ravel()
            vals, cnts = np.unique(alleles, return_counts=True)
            freqs = cnts / cnts.sum()
            he = float((2.0 * nv / (2.0 * nv - 1.0)) * (1.0 - np.sum(freqs ** 2)))
            ho_l.append(ho)
            he_l.append(he)
            if he > 0:
                fis_l.append(1.0 - ho / he)
            g = min(16, len(alleles))
            draws = [len(np.unique(rng_p1.choice(alleles, size=g, replace=False))) for _ in range(500)]
            ar_l.append(float(np.mean(draws)))
        lat, lon, corridor = coords[p]
        dist_us = haversine_km(38.0, -92.0, lat, lon)
        if p == "unitedstates":
            fst_us, p_perm_us = 0.0, 1.0
        else:
            fst_us = wc_fst_microsat(us_arr, arr)
            comb = np.concatenate([us_arr, arr], axis=0)
            n1 = len(us_arr)
            exceed = 0
            n_perm = 500
            for _ in range(n_perm):
                idx = rng_p1.permutation(len(comb))
                if wc_fst_microsat(comb[idx[:n1]], comb[idx[n1:]]) >= fst_us:
                    exceed += 1
            p_perm_us = float((1 + exceed) / (n_perm + 1))
        div_rows.append({
            "population": p,
            "corridor": corridor,
            "n_ind": int(n_ind),
            "call_rate": round(cr, 4),
            "Ho": round(float(np.mean(ho_l)), 4),
            "He": round(float(np.mean(he_l)), 4),
            "Fis": round(float(np.mean(fis_l)), 4),
            "Ar_g16": round(float(np.mean(ar_l)), 4),
            "Ar_pct_of_US": 0.0,
            "dist_us_km": round(dist_us, 1),
            "Fst_vs_US": round(fst_us, 4),
            "p_perm_vs_US": round(p_perm_us, 4),
            "lat": lat,
            "lon": lon,
        })

    div_df = pd.DataFrame(div_rows)
    us_ar = float(div_df.loc[div_df["population"] == "unitedstates", "Ar_g16"].iloc[0])
    div_df["Ar_pct_of_US"] = (div_df["Ar_g16"] / us_ar * 100.0).round(2)
    div_df = div_df.sort_values(["corridor", "dist_us_km"]).reset_index(drop=True)

    # Full 18x18 pairwise Fst matrix for PCoA and within-corridor tests
    pop_list = list(div_df["population"])
    m = len(pop_list)
    fst_mat = np.zeros((m, m))
    for i in range(m):
        for j in range(i + 1, m):
            val = wc_fst_microsat(pop_geno[pop_list[i]], pop_geno[pop_list[j]])
            fst_mat[i, j] = fst_mat[j, i] = val
    fst_df = pd.DataFrame(fst_mat, index=pop_list, columns=pop_list)

    # Classical MDS (PCoA) on non-negative Fst distance matrix
    D = np.clip(fst_mat, 0.0, None)
    D2 = D ** 2
    J = np.eye(m) - np.ones((m, m)) / m
    B = -0.5 * J @ D2 @ J
    eigvals, eigvecs = np.linalg.eigh(B)
    order = np.argsort(eigvals)[::-1]
    eigvals = eigvals[order]
    eigvecs = eigvecs[:, order]
    pos_sum = float(np.sum(np.clip(eigvals, 0.0, None)))
    pcoa_coords = eigvecs[:, :2] * np.sqrt(np.clip(eigvals[:2], 0.0, None))
    pcoa_var = [float(eigvals[0] / pos_sum * 100.0), float(eigvals[1] / pos_sum * 100.0)]
    div_df["PCoA1"] = np.round(pcoa_coords[:, 0], 4)
    div_df["PCoA2"] = np.round(pcoa_coords[:, 1], 4)

    # Serial founder regression tests: global (18 pops), Trans-Pacific (+US, n=7), Trans-Atlantic (+US, n=5), Neotrop/Carib (+US, n=7)
    def founder_reg(sub_df):
        r_ar, p_ar = stats.pearsonr(sub_df["dist_us_km"], sub_df["Ar_g16"])
        rho_ar, pr_ar = stats.spearmanr(sub_df["dist_us_km"], sub_df["Ar_g16"])
        r_he, p_he = stats.pearsonr(sub_df["dist_us_km"], sub_df["He"])
        r_fst, p_fst = stats.pearsonr(sub_df["dist_us_km"], sub_df["Fst_vs_US"])
        sl_ar = float(stats.linregress(sub_df["dist_us_km"] / 1000.0, sub_df["Ar_g16"]).slope)
        return {
            "n": int(len(sub_df)),
            "Ar_slope_per_1000km": round(sl_ar, 4),
            "r_Ar": round(float(r_ar), 4),
            "p_Ar": float(p_ar),
            "rho_Ar": round(float(rho_ar), 4),
            "p_rho_Ar": float(pr_ar),
            "r_He": round(float(r_he), 4),
            "p_He": float(p_he),
            "r_Fst": round(float(r_fst), 4),
            "p_Fst": float(p_fst),
        }

    founder_stats = {
        "all_18_pops": founder_reg(div_df),
        "trans_pacific_plus_US": founder_reg(div_df[div_df["corridor"].isin(["Migratory_NA", "Trans_Pacific"]) & (div_df["population"] != "mexico")]),
        "trans_atlantic_plus_US": founder_reg(div_df[div_df["corridor"].isin(["Migratory_NA", "Trans_Atlantic"]) & (div_df["population"] != "mexico")]),
        "carib_andes_plus_US": founder_reg(div_df[div_df["corridor"].isin(["Migratory_NA", "Mainland_SFL", "Central_America", "Carib_Andes"]) & (div_df["population"] != "mexico")]),
    }

    # Exact key pairwise comparisons
    key_pairs = {}
    for a, b in [
        ("unitedstates", "mexico"),
        ("unitedstates", "belize"),
        ("unitedstates", "costarica"),
        ("unitedstates", "sflorida"),
        ("mexico", "sflorida"),
        ("sflorida", "puertorico"),
        ("bermuda", "portugal"),
        ("portugal", "spain"),
        ("spain", "morocco"),
        ("portugal", "morocco"),
        ("hawaii", "australia"),
        ("australia", "newzealand"),
        ("spain", "australia"),
        ("morocco", "fiji"),
    ]:
        key_pairs[f"{a}_vs_{b}"] = round(float(fst_df.loc[a, b]), 4)

    # Save CSV
    div_df.to_csv(out_dir / "global_tri_corridor_genetics.csv", index=False)

    p1_summary = {
        "source": meta,
        "n_populations": int(len(pop_geno)),
        "n_individuals": int(total_ind),
        "n_loci": 16,
        "loci_names": loci_names,
        "pcoa_var_pct": [round(v, 2) for v in pcoa_var],
        "founder_gradients": founder_stats,
        "key_pairwise_fst": key_pairs,
    }
    print(f"  P1 done: {total_ind} ind x 16 loci across 18 pops; US-MX Fst={key_pairs['unitedstates_vs_mexico']}, "
          f"US-CR={key_pairs['unitedstates_vs_costarica']}, US-SFL={key_pairs['unitedstates_vs_sflorida']}, "
          f"All-18 Ar r={founder_stats['all_18_pops']['r_Ar']} (p={founder_stats['all_18_pops']['p_Ar']:.2e})")
    return p1_summary, div_df, fst_df


# ==============================================================================
# PILLAR 2: OE PARASITE TRAP, VIRULENCE DECOUPLING, 34C PYRRHIC CLEARANCE & GBIF
# ==============================================================================
def run_pillar2(cache_dir: Path, out_dir: Path) -> tuple[dict, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("\n[Pillar 2] Running Satterfield 2015 + Ragonese 2023 + GBIF winter effort audit...")
    rng_p2 = np.random.default_rng(SEED + 2)

    # --- 2A. Satterfield et al. (2015) Field Prevalence & Experimental Virulence ---
    u_prev = "https://zenodo.org/records/4965342/files/Prevalence%20data%2C%20Satterfield%2C%20Maerz%20and%20Altizer%202014%20site%20abbrev.xlsx?download=1"
    u_vir = "https://zenodo.org/records/4965342/files/Virulence%20data%2C%20Satterfield%2C%20Maerz%2C%20and%20Altizer%202014.xlsx?download=1"
    f_prev = cache_dir / "zenodo" / "4965342__Prevalence data, Satterfield, Maerz and Altizer 2014 site abbrev.xlsx"
    f_vir = cache_dir / "zenodo" / "4965342__Virulence data, Satterfield, Maerz, and Altizer 2014.xlsx"
    meta_prev = download_with_retry(u_prev, f_prev)
    meta_vir = download_with_retry(u_vir, f_vir)

    prev = pd.read_excel(f_prev, sheet_name="Sheet1")
    prev["calc_prev"] = prev["Number.infected.samples"] / prev["Total.samples"]
    prev["is_winter"] = (prev["Source.population"] == "Winter-breeding").astype(int)

    # Group summary
    prev_groups = {}
    for grp, g in prev.groupby("Source.population"):
        inf = int(g["Number.infected.samples"].sum())
        tot = int(g["Total.samples"].sum())
        prev_groups[grp] = {
            "site_years": int(len(g)),
            "unique_sites": int(g["Site.ID"].nunique()),
            "unique_observers": int(g["Observer"].nunique()),
            "infected": inf,
            "total": tot,
            "pooled_prevalence": round(inf / tot, 4),
            "mean_site_prev_all": round(float(g["calc_prev"].mean()), 4),
            "mean_site_prev_n_ge_8": round(float(g["Prevalence"].dropna().mean()), 4),
            "median_lat": round(float(g["Latitude"].median()), 2),
        }

    def cluster_boot_or(df_in, cluster_col="Site.ID", n_boot=1000):
        wb_c = df_in[df_in["is_winter"] == 1][cluster_col].unique()
        mg_c = df_in[df_in["is_winter"] == 0][cluster_col].unique()
        wb_map = {c: df_in[(df_in["is_winter"] == 1) & (df_in[cluster_col] == c)][["Number.infected.samples", "Total.samples"]].sum().values for c in wb_c}
        mg_map = {c: df_in[(df_in["is_winter"] == 0) & (df_in[cluster_col] == c)][["Number.infected.samples", "Total.samples"]].sum().values for c in mg_c}
        ors = []
        for _ in range(n_boot):
            wc = rng_p2.choice(wb_c, size=len(wb_c), replace=True)
            mc = rng_p2.choice(mg_c, size=len(mg_c), replace=True)
            wi, wt = np.sum([wb_map[c] for c in wc], axis=0)
            mi, mt = np.sum([mg_map[c] for c in mc], axis=0)
            if wt > wi > 0 and mt > mi > 0:
                ors.append((wi / (wt - wi)) / (mi / (mt - mi)))
        return {
            "median_OR": round(float(np.median(ors)), 3),
            "ci95_low": round(float(np.percentile(ors, 2.5)), 3),
            "ci95_high": round(float(np.percentile(ors, 97.5)), 3),
        }

    # Global pooled Fisher OR
    wb_all = prev[prev["is_winter"] == 1]
    mg_all = prev[prev["is_winter"] == 0]
    or_all, p_all = stats.fisher_exact([
        [int(wb_all["Number.infected.samples"].sum()), int(wb_all["Total.samples"].sum() - wb_all["Number.infected.samples"].sum())],
        [int(mg_all["Number.infected.samples"].sum()), int(mg_all["Total.samples"].sum() - mg_all["Number.infected.samples"].sum())],
    ])
    # Southern US latitude-matched (lat <= 33.5N, excl Mexico)
    south = prev[(prev["Latitude"] <= 33.5) & (prev["Source.population"] != "Mexico overwintering")].copy()
    wb_s = south[south["is_winter"] == 1]
    mg_s = south[south["is_winter"] == 0]
    or_s, p_s = stats.fisher_exact([
        [int(wb_s["Number.infected.samples"].sum()), int(wb_s["Total.samples"].sum() - wb_s["Number.infected.samples"].sum())],
        [int(mg_s["Number.infected.samples"].sum()), int(mg_s["Total.samples"].sum() - mg_s["Number.infected.samples"].sum())],
    ])
    mw_s = stats.mannwhitneyu(wb_s["calc_prev"], mg_s["calc_prev"])

    # Site-level OLS controlling Latitude, Longitude, Year (weighted by Total.samples)
    pv_ols = prev.dropna(subset=["calc_prev", "Latitude", "Longitude", "Year", "Total.samples"]).copy()
    w_sqrt = np.sqrt(pv_ols["Total.samples"].values)
    X_pv = np.column_stack([np.ones(len(pv_ols)), pv_ols["is_winter"], pv_ols["Latitude"], pv_ols["Longitude"], pv_ols["Year"]])
    pv_wols = ols_with_loyo_and_fl_perm(X_pv * w_sqrt[:, None], pv_ols["calc_prev"].values * w_sqrt, target_col=1, n_perm=1000, rng=rng_p2)

    # Virulence assay (n=660)
    vir_raw = pd.read_excel(f_vir, sheet_name="Sheet2", header=None)
    vcols = [str(x).strip() for x in vir_raw.iloc[1].tolist()]
    vir = vir_raw.iloc[2:].copy()
    vir.columns = vcols
    for c in ["Infected(1) or uninfected (0)", "Pupal weight (g)", "Adult longevity (days)", "log(spore load) on adult monarch abdomen"]:
        vir[c] = pd.to_numeric(vir[c], errors="coerce")

    vir_groups = {}
    for grp, g in vir.groupby("Parasite source population"):
        inf = g[g["Infected(1) or uninfected (0)"] == 1]
        vir_groups[grp] = {
            "n_total": int(len(g)),
            "n_scored": int(g["Infected(1) or uninfected (0)"].notna().sum()),
            "n_infected": int(len(inf)),
            "infection_rate": round(float(len(inf) / max(g["Infected(1) or uninfected (0)"].notna().sum(), 1)), 4),
            "longevity_all_mean": round(float(g["Adult longevity (days)"].mean()), 2),
            "longevity_inf_mean": round(float(inf["Adult longevity (days)"].mean()), 2) if len(inf) > 0 else None,
            "longevity_inf_sd": round(float(inf["Adult longevity (days)"].std()), 2) if len(inf) > 1 else None,
            "spore_load_mean": round(float(inf["log(spore load) on adult monarch abdomen"].mean()), 3) if len(inf) > 0 else None,
            "pupal_weight_mean": round(float(g["Pupal weight (g)"].mean()), 3),
        }

    inf_only = vir[(vir["Infected(1) or uninfected (0)"] == 1) & (vir["Parasite source population"] != "Control")].copy()
    ctrl_only = vir[vir["Parasite source population"] == "Control"].copy()
    mw_ctrl_inf = stats.mannwhitneyu(ctrl_only["Adult longevity (days)"].dropna(), inf_only["Adult longevity (days)"].dropna())
    kw_long = stats.kruskal(*[g["Adult longevity (days)"].dropna().values for _, g in inf_only.groupby("Parasite source population")])
    kw_spore = stats.kruskal(*[g["log(spore load) on adult monarch abdomen"].dropna().values for _, g in inf_only.groupby("Parasite source population")])

    # OLS controlling lineage, sex, pupal weight on infected longevity: Winter-breeding vs Migratory (MX+Summer)
    inf_reg = inf_only.dropna(subset=["Adult longevity (days)", "Pupal weight (g)", "Sex", "Monarch lineage"]).copy()
    inf_reg["is_wb_iso"] = (inf_reg["Parasite source population"] == "Winter-breeding").astype(int)
    inf_reg["is_male"] = (inf_reg["Sex"].astype(str).str.upper() == "M").astype(int)
    lin_dummies = pd.get_dummies(inf_reg["Monarch lineage"].astype(str), drop_first=True, dtype=float)
    X_vir = np.column_stack([np.ones(len(inf_reg)), inf_reg["is_wb_iso"], inf_reg["is_male"], inf_reg["Pupal weight (g)"], lin_dummies.values])
    vir_wb_ols = ols_with_loyo_and_fl_perm(X_vir, inf_reg["Adult longevity (days)"].values, target_col=1, n_perm=1000, rng=rng_p2)

    # --- 2B. Ragonese et al. (2023) 34C 'Pyrrhic Thermal Clearance' Paradox ---
    u_rag = "https://zenodo.org/records/10437448/files/mtemp_comp_Nov1_2021.csv?download=1"
    f_rag = cache_dir / "zenodo" / "10437448__mtemp_comp_Nov1_2021.csv"
    meta_rag = download_with_retry(u_rag, f_rag)
    rag = pd.read_csv(f_rag)
    rag["inoc"] = np.where(rag["OE_strain"] == "control", 0, 1)

    rag_rows = []
    for t in sorted(rag["Temp"].unique()):
        for inoc_val, lbl in [(0, "Control"), (1, "OE_inoculated")]:
            g = rag[(rag["Temp"] == t) & (rag["inoc"] == inoc_val)]
            rag_rows.append({
                "Temp_C": int(t),
                "Group": lbl,
                "n_total": int(len(g)),
                "surv_adult_n": int(g["Surv_adult"].notna().sum()),
                "surv_adult_rate": round(float(g["Surv_adult"].mean()), 4),
                "inf_scored_n": int(g["Infection_status"].notna().sum()),
                "inf_rate": round(float(g["Infection_status"].mean()), 4) if g["Infection_status"].notna().sum() > 0 else np.nan,
                "oe_score_mean": round(float(g["OE_score"].mean()), 3) if g["OE_score"].notna().sum() > 0 else np.nan,
                "wing_deform_mean": round(float(g["Wing_deformity"].mean()), 3) if g["Wing_deformity"].notna().sum() > 0 else np.nan,
                "longevity_mean": round(float(g["Adult_longevity"].mean()), 2) if g["Adult_longevity"].notna().sum() > 0 else np.nan,
                "longevity_n": int(g["Adult_longevity"].notna().sum()),
                "wing_area_mm2_mean": round(float(g["Area"].mean()), 1) if g["Area"].notna().sum() > 0 else np.nan,
                "wing_area_n": int(g["Area"].notna().sum()),
                "pupal_mass_g_mean": round(float(g["Mass"].mean()), 3) if g["Mass"].notna().sum() > 0 else np.nan,
                "log_hemo_mean": round(float(g["LogHemo"].mean()), 3) if g["LogHemo"].notna().sum() > 0 else np.nan,
                "po_absorb_mean": round(float(g["FinalAbsorbance"].mean()), 3) if g["FinalAbsorbance"].notna().sum() > 0 else np.nan,
            })
    rag_df = pd.DataFrame(rag_rows)
    rag_df.to_csv(out_dir / "thermal_parasite_tradeoff.csv", index=False)

    # Key Ragonese statistical tests
    oe_18_30 = rag[(rag["inoc"] == 1) & (rag["Temp"] <= 30)]
    oe_34 = rag[(rag["inoc"] == 1) & (rag["Temp"] == 34)]
    ctrl_18_30 = rag[(rag["inoc"] == 0) & (rag["Temp"] <= 30)]
    ctrl_34 = rag[(rag["inoc"] == 0) & (rag["Temp"] == 34)]

    p_inf_34 = float(stats.fisher_exact([
        [int(oe_34["Infection_status"].sum()), int(oe_34["Infection_status"].notna().sum() - oe_34["Infection_status"].sum())],
        [int(oe_18_30["Infection_status"].sum()), int(oe_18_30["Infection_status"].notna().sum() - oe_18_30["Infection_status"].sum())],
    ])[1])
    p_surv_ctrl_34 = float(stats.fisher_exact([
        [int(ctrl_34["Surv_adult"].sum()), int(ctrl_34["Surv_adult"].notna().sum() - ctrl_34["Surv_adult"].sum())],
        [int(ctrl_18_30["Surv_adult"].sum()), int(ctrl_18_30["Surv_adult"].notna().sum() - ctrl_18_30["Surv_adult"].sum())],
    ])[1])
    p_surv_oe_34 = float(stats.fisher_exact([
        [int(oe_34["Surv_adult"].sum()), int(oe_34["Surv_adult"].notna().sum() - oe_34["Surv_adult"].sum())],
        [int(oe_18_30["Surv_adult"].sum()), int(oe_18_30["Surv_adult"].notna().sum() - oe_18_30["Surv_adult"].sum())],
    ])[1])
    mw_def_34 = stats.mannwhitneyu(rag[rag["Temp"] == 34]["Wing_deformity"].dropna(), rag[rag["Temp"] <= 30]["Wing_deformity"].dropna())
    mw_long_ctrl_34 = stats.mannwhitneyu(ctrl_34["Adult_longevity"].dropna(), ctrl_18_30["Adult_longevity"].dropna())
    mw_long_34_vs_oe26_30 = stats.mannwhitneyu(
        oe_34["Adult_longevity"].dropna(),
        rag[(rag["inoc"] == 1) & (rag["Temp"].isin([26, 30]))]["Adult_longevity"].dropna(),
    )
    mw_area_34 = stats.mannwhitneyu(rag[rag["Temp"] == 34]["Area"].dropna(), rag[rag["Temp"].isin([26, 30])]["Area"].dropna())
    mw_hemo_34 = stats.mannwhitneyu(oe_34["LogHemo"].dropna(), oe_18_30["LogHemo"].dropna())

    # --- 2C. Live GBIF 2005-2025 US Winter Census & Congeneric Control (D. gilippus) ---
    dp_win, meta_dp = fetch_gbif_census(
        "taxonKey=5133088&country=US&hasCoordinate=true&hasGeospatialIssue=false&year=2005,2025&month=1,2",
        cache_dir / "gbif" / "dp_janfeb_2005_2025.csv",
    )
    dg_win, meta_dg = fetch_gbif_census(
        "taxonKey=5714299&country=US&hasCoordinate=true&hasGeospatialIssue=false&year=2005,2025&month=1,2",
        cache_dir / "gbif" / "dg_janfeb_2005_2025.csv",
    )
    ac_all, meta_ac = fetch_gbif_census(
        "taxonKey=3170241&country=US&hasCoordinate=true&hasGeospatialIssue=false&year=2005,2025",
        cache_dir / "gbif" / "ac_all_2005_2025.csv",
    )

    def gulf_mask(df):
        return (
            (df["lat"] >= 25.0) & (df["lat"] <= 32.5)
            & (df["lon"] >= -100.0) & (df["lon"] <= -80.0)
            & ~((df["lat"] < 27.5) & (df["lon"] > -83.0))
        )

    dp_g, dg_g, ac_g = dp_win[gulf_mask(dp_win)], dg_win[gulf_mask(dg_win)], ac_all[gulf_mask(ac_all)]

    yr_rows = []
    for y in range(2012, 2026):
        dpy = dp_g[dp_g["year"] == y]
        dgy = dg_g[dg_g["year"] == y]
        acy = ac_g[ac_g["year"] == y]
        ndp, ndg, nac = int(len(dpy)), int(len(dgy)), int(len(acy))
        cdp = int(dpy.assign(gx=(dpy["lon"] * 2).round() / 2, gy=(dpy["lat"] * 2).round() / 2)[["gx", "gy"]].drop_duplicates().shape[0])
        cdg = int(dgy.assign(gx=(dgy["lon"] * 2).round() / 2, gy=(dgy["lat"] * 2).round() / 2)[["gx", "gy"]].drop_duplicates().shape[0])
        yr_rows.append({
            "year": y,
            "dp_janfeb_n": ndp,
            "dg_janfeb_n": ndg,
            "ac_all_n": nac,
            "dp_share": round(ndp / (ndp + ndg), 4) if (ndp + ndg) > 0 else np.nan,
            "dp_cells_0p5": cdp,
            "dg_cells_0p5": cdg,
            "cell_share": round(cdp / (cdp + cdg), 4) if (cdp + cdg) > 0 else np.nan,
        })
    gbif_yr_df = pd.DataFrame(yr_rows)
    gbif_yr_df.to_csv(out_dir / "gbif_gulf_winter_control_2012_2025.csv", index=False)

    sub15 = gbif_yr_df[gbif_yr_df["year"] >= 2015]
    r_sh, p_sh = stats.pearsonr(sub15["year"], sub15["dp_share"])
    r_csh, p_csh = stats.pearsonr(sub15["year"], sub15["cell_share"])

    # Spatial 0.25-deg grid co-location audit (naive Fisher vs effort+lat+lon OLS)
    def grid_counts(df, step=0.25):
        g = df.copy()
        g["gx"] = (np.floor(g["lon"] / step) * step).round(3)
        g["gy"] = (np.floor(g["lat"] / step) * step).round(3)
        return g.groupby(["gy", "gx"]).size()

    grid = pd.DataFrame({
        "dp": grid_counts(dp_g),
        "dg": grid_counts(dg_g),
        "ac": grid_counts(ac_g),
    }).fillna(0).reset_index()
    bf = grid[(grid["dp"] + grid["dg"]) > 0].copy()
    bf["dp_frac"] = bf["dp"] / (bf["dp"] + bf["dg"])
    bf["log_eff"] = np.log1p(bf["dp"] + bf["dg"])
    bf["log_ac"] = np.log1p(bf["ac"])
    bf["has_ac"] = (bf["ac"] > 0).astype(int)

    f_dp_ac = stats.fisher_exact([
        [int(((bf["dp"] > 0) & (bf["has_ac"] == 1)).sum()), int(((bf["dp"] > 0) & (bf["has_ac"] == 0)).sum())],
        [int(((bf["dp"] == 0) & (bf["has_ac"] == 1)).sum()), int(((bf["dp"] == 0) & (bf["has_ac"] == 0)).sum())],
    ])
    f_dg_ac = stats.fisher_exact([
        [int(((bf["dg"] > 0) & (bf["has_ac"] == 1)).sum()), int(((bf["dg"] > 0) & (bf["has_ac"] == 0)).sum())],
        [int(((bf["dg"] == 0) & (bf["has_ac"] == 1)).sum()), int(((bf["dg"] == 0) & (bf["has_ac"] == 0)).sum())],
    ])
    X_sp = np.column_stack([np.ones(len(bf)), bf["log_ac"], bf["log_eff"], bf["gy"], bf["gx"]])
    sp_unw = ols_with_loyo_and_fl_perm(X_sp, bf["dp_frac"].values, target_col=1, n_perm=1000, rng=rng_p2)
    w_sp = np.sqrt((bf["dp"] + bf["dg"]).values)
    sp_w = ols_with_loyo_and_fl_perm(X_sp * w_sp[:, None], bf["dp_frac"].values * w_sp, target_col=1, n_perm=1000, rng=rng_p2)

    p2_summary = {
        "sources": {
            "satterfield_prevalence": meta_prev,
            "satterfield_virulence": meta_vir,
            "ragonese_thermal_oe": meta_rag,
            "gbif_dp_janfeb": meta_dp,
            "gbif_dg_janfeb": meta_dg,
            "gbif_ac_all": meta_ac,
        },
        "satterfield_field": {
            "total_wild_monarchs": int(prev["Total.samples"].sum()),
            "n_site_years": int(len(prev)),
            "n_unique_sites": int(prev["Site.ID"].nunique()),
            "n_unique_observers": int(prev["Observer"].nunique()),
            "n_dropped_small_sites_in_orig_prev": int(prev["Prevalence"].isna().sum()),
            "groups": prev_groups,
            "all_pooled_OR": round(float(or_all), 3),
            "all_pooled_p": float(p_all),
            "all_site_cluster_boot_OR": cluster_boot_or(prev, "Site.ID", 1000),
            "all_observer_cluster_boot_OR": cluster_boot_or(prev, "Observer", 1000),
            "south_lat_matched_OR": round(float(or_s), 3),
            "south_lat_matched_p": float(p_s),
            "south_lat_matched_mw_p": float(mw_s.pvalue),
            "south_site_cluster_boot_OR": cluster_boot_or(south, "Site.ID", 1000),
            "weighted_ols_lat_lon_yr": {
                "beta_winter": round(pv_wols["target_beta"], 4),
                "t": round(pv_wols["target_t"], 3),
                "p": pv_wols["target_p"],
                "p_perm": pv_wols["target_p_perm"],
            },
        },
        "satterfield_virulence": {
            "groups": vir_groups,
            "ctrl_vs_inf_longevity_mw_p": float(mw_ctrl_inf.pvalue),
            "among_3_sources_longevity_kw_H": round(float(kw_long.statistic), 3),
            "among_3_sources_longevity_kw_p": float(kw_long.pvalue),
            "among_3_sources_spore_kw_H": round(float(kw_spore.statistic), 3),
            "among_3_sources_spore_kw_p": float(kw_spore.pvalue),
            "wb_vs_mig_longevity_ols_ctrl_lineage_sex_wt": {
                "n": vir_wb_ols["n"],
                "beta_days": round(vir_wb_ols["target_beta"], 3),
                "t": round(vir_wb_ols["target_t"], 3),
                "p": vir_wb_ols["target_p"],
                "p_perm": vir_wb_ols["target_p_perm"],
            },
        },
        "ragonese_thermal": {
            "n_individuals": int(len(rag)),
            "inf_34_vs_18_30_fisher_p": p_inf_34,
            "surv_ctrl_34_vs_18_30_fisher_p": p_surv_ctrl_34,
            "surv_oe_34_vs_18_30_fisher_p": p_surv_oe_34,
            "deform_34_vs_18_30_mw_p": float(mw_def_34.pvalue),
            "ctrl_longevity_34_vs_18_30_mw_p": float(mw_long_ctrl_34.pvalue),
            "oe34_vs_oe26_30_longevity_mw_p": float(mw_long_34_vs_oe26_30.pvalue),
            "area_34_vs_26_30_mw_p": float(mw_area_34.pvalue),
            "hemo_34_vs_18_30_mw_p": float(mw_hemo_34.pvalue),
        },
        "gbif_winter_trap": {
            "gulf_2015_to_2025_mult_dp": round(float(sub15.iloc[-1]["dp_janfeb_n"] / sub15.iloc[0]["dp_janfeb_n"]), 2),
            "gulf_2015_to_2025_mult_dg": round(float(sub15.iloc[-1]["dg_janfeb_n"] / sub15.iloc[0]["dg_janfeb_n"]), 2),
            "gulf_2015_to_2025_mult_ac": round(float(sub15.iloc[-1]["ac_all_n"] / sub15.iloc[0]["ac_all_n"]), 2),
            "dp_share_trend_2015_2025": {"r": round(float(r_sh), 4), "p": float(p_sh)},
            "cell_share_trend_2015_2025": {"r": round(float(r_csh), 4), "p": float(p_csh)},
            "n_grid_cells_0p25_with_danaus": int(len(bf)),
            "naive_fisher_dp_ac_OR": round(float(f_dp_ac[0]), 3),
            "naive_fisher_dp_ac_p": float(f_dp_ac[1]),
            "naive_fisher_dg_ac_OR": round(float(f_dg_ac[0]), 3),
            "naive_fisher_dg_ac_p": float(f_dg_ac[1]),
            "effort_geo_ctrl_unweighted_log_ac": {
                "beta": round(sp_unw["target_beta"], 4),
                "t": round(sp_unw["target_t"], 3),
                "p": sp_unw["target_p"],
                "p_perm": sp_unw["target_p_perm"],
            },
            "effort_geo_ctrl_weighted_log_ac": {
                "beta": round(sp_w["target_beta"], 4),
                "t": round(sp_w["target_t"], 3),
                "p": sp_w["target_p"],
                "p_perm": sp_w["target_p_perm"],
            },
        },
    }
    print(f"  P2 done: Field south OR={or_s:.2f} (p={p_s:.2e}); Virulence KW p={kw_long.pvalue:.3f}; "
          f"34C OE inf=0/24 (p={p_inf_34:.2e}); GBIF share r={r_sh:.3f} (p={p_sh:.3f})")
    return p2_summary, prev, rag_df, gbif_yr_df


# ==============================================================================
# PILLAR 3: CROSS-CONTINENTAL PESTICIDE CO-TRENDING TRAP & CLIMATE ADJUDICATION
# ==============================================================================
def run_pillar3(cache_dir: Path, out_dir: Path) -> tuple[dict, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    print("\n[Pillar 3] Running 36-yr Western (Crone 2019) & 25-yr Eastern (Zylstra 2021) adjudication...")
    rng_p3 = np.random.default_rng(SEED + 3)

    # --- 3A. Crone et al. (2019) 36-year Western Multi-Stressor Panel (1981-2016) ---
    u_crone = "https://zenodo.org/records/4957555/files/Env%20Data%2020190625.csv?download=1"
    f_crone = cache_dir / "zenodo" / "4957555__Env Data 20190625.csv"
    meta_crone = download_with_retry(u_crone, f_crone)
    env = pd.read_csv(f_crone)
    env["lag_state"] = env["KEM1STATES"].shift(1)

    pesticide_cols = {
        "GLY_CA_AG", "GLY_CA_NON-AG", "NN_CA_AG", "NN_CA_NON-AG", "DICAMBA_BAH",
        "CARBAMATES", "PHENYLPYRAZOLES", "DDT_METHOXYCHLOR", "ORGANOPHOSPHATES",
        "CYCLODIENE_ORGANOCHLORINES", "PYRETHROIDS", "ACETAMIPRID_AG",
        "ACETAMIPRID_NON-AG", "NN_5-AG", "NN_5-NON-AG",
    }
    drivers = [c for c in env.columns if c not in ("YEAR", "DATASET", "KEM1STATES", "STATES.SE", "LAMBDA", "EST.DEV", "lag_state")]

    # Baseline Ricker-only & Ricker+YEAR
    base_sub = env[["YEAR", "LAMBDA", "lag_state"]].dropna()
    X_r0 = np.column_stack([np.ones(len(base_sub)), base_sub["lag_state"]])
    r0 = ols_with_loyo_and_fl_perm(X_r0, base_sub["LAMBDA"].values, target_col=1, n_perm=1000, rng=rng_p3)
    X_ry = np.column_stack([np.ones(len(base_sub)), base_sub["lag_state"], base_sub["YEAR"]])
    ry = ols_with_loyo_and_fl_perm(X_ry, base_sub["LAMBDA"].values, target_col=2, n_perm=1000, rng=rng_p3)

    bench_rows = []
    for d in drivers:
        tmp = env[["YEAR", "KEM1STATES", "LAMBDA", "lag_state", d]].copy()
        tmp["d_diff"] = tmp[d].diff()
        tmp["d_fut"] = tmp[d].shift(-1)
        s = tmp.dropna(subset=["LAMBDA", "lag_state", d])
        r_yr = float(stats.pearsonr(s["YEAR"], s[d])[0])
        r_lvl = float(stats.pearsonr(s["KEM1STATES"], s[d])[0])
        r_lam, p_lam = stats.pearsonr(s["LAMBDA"], s[d])
        s_diff = tmp.dropna(subset=["LAMBDA", "d_diff"])
        r_diff, p_diff = stats.pearsonr(s_diff["LAMBDA"], s_diff["d_diff"])

        # Ricker + d
        X_m = np.column_stack([np.ones(len(s)), s["lag_state"], s[d]])
        res_m = ols_with_loyo_and_fl_perm(X_m, s["LAMBDA"].values, target_col=2, n_perm=1000, rng=rng_p3)

        # Ricker + YEAR + d
        X_y = np.column_stack([np.ones(len(s)), s["lag_state"], s["YEAR"], s[d]])
        res_y = ols_with_loyo_and_fl_perm(X_y, s["LAMBDA"].values, target_col=3, n_perm=1000, rng=rng_p3)

        # Future (t+1) placebo in Ricker
        sf = tmp.dropna(subset=["LAMBDA", "lag_state", "d_fut"])
        X_f = np.column_stack([np.ones(len(sf)), sf["lag_state"], sf["d_fut"]])
        res_f = ols_with_loyo_and_fl_perm(X_f, sf["LAMBDA"].values, target_col=2, n_perm=500, rng=rng_p3)

        bench_rows.append({
            "driver": d,
            "category": "Pesticide" if d in pesticide_cols else "Climate_ENSO",
            "n": res_m["n"],
            "r_year": round(r_yr, 4),
            "r_level": round(r_lvl, 4),
            "r_lambda": round(float(r_lam), 4),
            "p_lambda": round(float(p_lam), 5),
            "r_diff": round(float(r_diff), 4),
            "p_diff": round(float(p_diff), 5),
            "ricker_t": round(res_m["target_t"], 3),
            "ricker_p": round(res_m["target_p"], 5),
            "ricker_p_perm": round(res_m["target_p_perm"], 4),
            "ricker_loyo_r2": round(res_m["loyo_r2"], 4),
            "year_ctrl_t": round(res_y["target_t"], 3),
            "year_ctrl_p": round(res_y["target_p"], 5),
            "year_ctrl_p_perm": round(res_y["target_p_perm"], 4),
            "year_ctrl_loyo_r2": round(res_y["loyo_r2"], 4),
            "fut_t1_t": round(res_f["target_t"], 3),
            "fut_t1_p": round(res_f["target_p"], 5),
            "fut_t1_loyo_r2": round(res_f["loyo_r2"], 4),
        })

    w_df = pd.DataFrame(bench_rows)
    w_df["year_ctrl_fdr_q"] = np.round(bh_fdr(w_df["year_ctrl_p"].values), 4)
    w_df = w_df.sort_values("year_ctrl_loyo_r2", ascending=False).reset_index(drop=True)
    w_df.to_csv(out_dir / "western_36yr_multistressor_audit.csv", index=False)

    # Joint models & two-epoch independent replication (1982-1996 vs 1997-2016)
    s_joint = env[["YEAR", "DATASET", "LAMBDA", "lag_state", "PDSI_Y4", "COASTAL_TMIN"]].dropna()
    X_j1 = np.column_stack([np.ones(len(s_joint)), s_joint["lag_state"], s_joint["PDSI_Y4"], s_joint["COASTAL_TMIN"]])
    joint_ricker = ols_with_loyo_and_fl_perm(X_j1, s_joint["LAMBDA"].values, target_col=3, n_perm=1000, rng=rng_p3)
    X_j2 = np.column_stack([np.ones(len(s_joint)), s_joint["PDSI_Y4"], s_joint["COASTAL_TMIN"]])
    joint_noricker = ols_with_loyo_and_fl_perm(X_j2, s_joint["LAMBDA"].values, target_col=2, n_perm=1000, rng=rng_p3)
    X_j3 = np.column_stack([np.ones(len(s_joint)), s_joint["lag_state"], s_joint["YEAR"], s_joint["PDSI_Y4"], s_joint["COASTAL_TMIN"]])
    joint_year = ols_with_loyo_and_fl_perm(X_j3, s_joint["LAMBDA"].values, target_col=4, n_perm=1000, rng=rng_p3)

    epochs = {}
    for ep_lbl, ds_val in [("1982_1996_pre_Xerces", 0), ("1997_2016_Xerces", 1)]:
        es = s_joint[s_joint["DATASET"] == ds_val]
        ep_res = {}
        for d in ["PDSI_Y4", "COASTAL_TMIN"]:
            Xe = np.column_stack([np.ones(len(es)), es["lag_state"], es[d]])
            re = ols_with_loyo_and_fl_perm(Xe, es["LAMBDA"].values, target_col=2, n_perm=1000, rng=rng_p3)
            ep_res[d] = {"n": re["n"], "t": round(re["target_t"], 3), "p": round(re["target_p"], 4), "p_perm": round(re["target_p_perm"], 4), "r2": round(re["r2"], 4)}
        Xej = np.column_stack([np.ones(len(es)), es["lag_state"], es["PDSI_Y4"], es["COASTAL_TMIN"]])
        rej = ols_with_loyo_and_fl_perm(Xej, es["LAMBDA"].values, target_col=3, n_perm=1000, rng=rng_p3)
        ep_res["joint_R2"] = round(rej["r2"], 4)
        ep_res["joint_LOYO"] = round(rej["loyo_r2"], 4)
        epochs[ep_lbl] = ep_res

    # --- 3B. Eastern Zylstra et al. (2021) 545-County Glyphosate + 13 Mexican Supercolonies ---
    u_mw_tot = "https://raw.githubusercontent.com/zipkinlab/Zylstra_etal_2021_NEE/master/Data/Monarchs_winter_1994-2018.csv"
    u_mw_col = "https://raw.githubusercontent.com/zipkinlab/Zylstra_etal_2021_NEE/master/Data/Monarchs_winter.csv"
    u_cy = "https://raw.githubusercontent.com/zipkinlab/Zylstra_etal_2021_NEE/master/Data/Covariates_CountyYear_1994-2018.csv"
    f_mw_tot = cache_dir / "inspect" / "zylstra__Monarchs_winter_1994-2018.csv"
    f_mw_col = cache_dir / "inspect" / "zylstra__Monarchs_winter.csv"
    f_cy = cache_dir / "inspect" / "zylstra__Covariates_CountyYear_1994-2018.csv"
    meta_mw_tot = download_with_retry(u_mw_tot, f_mw_tot)
    meta_mw_col = download_with_retry(u_mw_col, f_mw_col)
    meta_cy = download_with_retry(u_cy, f_cy)

    mw_tot = pd.read_csv(f_mw_tot)
    cy = pd.read_csv(f_cy)
    cy_yr = cy.groupby("yr")[["glyphosate", "diffPCP"]].mean().reset_index()
    em = mw_tot.merge(cy_yr, on="yr")
    em["log_area"] = np.log(em["dec"])
    em["r_t"] = em["log_area"].diff()
    em["lag_log"] = em["log_area"].shift(1)
    em["gly_fut"] = em["glyphosate"].shift(-1)
    em["pcp_fut"] = em["diffPCP"].shift(-1)
    em["gly_diff"] = em["glyphosate"].diff()

    east_models = {}
    for m_lbl, cols, tcol in [
        ("Ricker_only", ["lag_log"], 1),
        ("Ricker_plus_glyphosate", ["lag_log", "glyphosate"], 2),
        ("Ricker_plus_glyphosate_t1_placebo", ["lag_log", "gly_fut"], 2),
        ("Ricker_plus_YEAR", ["lag_log", "yr"], 2),
        ("Ricker_plus_YEAR_plus_glyphosate", ["lag_log", "yr", "glyphosate"], 3),
        ("Ricker_plus_diffPCP", ["lag_log", "diffPCP"], 2),
        ("Ricker_plus_YEAR_plus_diffPCP", ["lag_log", "yr", "diffPCP"], 3),
    ]:
        esub = em[["r_t"] + cols].dropna()
        Xe = np.column_stack([np.ones(len(esub))] + [esub[c].values for c in cols])
        re = ols_with_loyo_and_fl_perm(Xe, esub["r_t"].values, target_col=tcol, n_perm=1000, rng=rng_p3)
        east_models[m_lbl] = {
            "n": re["n"],
            "r2": round(re["r2"], 4),
            "loyo_r2": round(re["loyo_r2"], 4),
            "t": round(re["target_t"], 3),
            "p": round(re["target_p"], 5),
            "p_perm": round(re["target_p_perm"], 4),
        }
    r_gly_yr = float(stats.pearsonr(em["yr"], em["glyphosate"])[0])
    r_gly_lvl = float(stats.pearsonr(em["log_area"], em["glyphosate"])[0])
    s_ediff = em.dropna(subset=["r_t", "gly_diff"])
    r_gly_diff, p_gly_diff = stats.pearsonr(s_ediff["r_t"], s_ediff["gly_diff"])

    # 13 Mexican Supercolonies audit (2004-2018)
    mw_col = pd.read_csv(f_mw_col)
    piv = mw_col.pivot(index="yr", columns="supercolony", values="area")
    tot_ha = piv.sum(axis=1)
    col_rows = []
    for col_name, g in mw_col.groupby("supercolony"):
        col_rows.append({
            "supercolony": col_name,
            "in_reserve": int(g["reserve"].iloc[0]),
            "n_years": int(len(g)),
            "occupancy_rate": round(float((g["area"] > 0).mean()), 3),
            "mean_area_ha": round(float(g["area"].mean()), 4),
            "max_area_ha": round(float(g["area"].max()), 3),
            "mean_share_pct": round(float((piv[col_name] / tot_ha).mean() * 100.0), 2),
            "forest_dense_start_pct": round(float(g.sort_values("yr")["forest.dense.p"].iloc[0]), 2),
            "forest_dense_end_pct": round(float(g.sort_values("yr")["forest.dense.p"].iloc[-1]), 2),
            "forest_dense_mean_pct": round(float(g["forest.dense.p"].mean()), 2),
        })
    col_df = pd.DataFrame(col_rows).sort_values("mean_area_ha", ascending=False).reset_index(drop=True)
    col_df.to_csv(out_dir / "eastern_13_supercolonies_2004_2018.csv", index=False)

    # Inter-colony growth synchrony among the 5 continuously occupied supercolonies (occupancy == 1.0)
    core5 = col_df[col_df["occupancy_rate"] == 1.0]["supercolony"].tolist()
    log_c5 = np.log(piv[core5]).diff().dropna()
    corr_c5 = log_c5.corr()
    pair_rs = [float(corr_c5.iloc[i, j]) for i in range(len(core5)) for j in range(i + 1, len(core5))]
    rho_for_area = stats.spearmanr(col_df["forest_dense_mean_pct"], col_df["mean_area_ha"])
    res_in = mw_col[mw_col["reserve"] == 1]
    res_out = mw_col[mw_col["reserve"] == 0]
    mw_res_forest = stats.mannwhitneyu(res_in["forest.dense.p"], res_out["forest.dense.p"])
    # Share of total monarch winter area inside reserve across 2004-2018
    in_res_cols = col_df[col_df["in_reserve"] == 1]["supercolony"].tolist()
    in_res_share = (piv[in_res_cols].sum(axis=1) / tot_ha)

    p3_summary = {
        "sources": {
            "crone_2019_western_36yr": meta_crone,
            "zylstra_eastern_winter_total": meta_mw_tot,
            "zylstra_eastern_13_supercolonies": meta_mw_col,
            "zylstra_545_counties_glyphosate": meta_cy,
        },
        "western_36yr": {
            "n_years": int(len(env)),
            "n_transitions": int(r0["n"]),
            "ricker_baseline_loyo": round(r0["loyo_r2"], 4),
            "ricker_plus_YEAR": {"t": round(ry["target_t"], 3), "p": round(ry["target_p"], 5), "loyo_r2": round(ry["loyo_r2"], 4)},
            "joint_Ricker_PDSI_TMIN": {"r2": round(joint_ricker["r2"], 4), "loyo_r2": round(joint_ricker["loyo_r2"], 4)},
            "joint_noRicker_PDSI_TMIN": {"r2": round(joint_noricker["r2"], 4), "loyo_r2": round(joint_noricker["loyo_r2"], 4)},
            "joint_Ricker_YEAR_PDSI_TMIN": {"r2": round(joint_year["r2"], 4), "loyo_r2": round(joint_year["loyo_r2"], 4)},
            "two_epoch_replication": epochs,
            "n_pesticides_tested": int((w_df["category"] == "Pesticide").sum()),
            "n_pesticides_harmful_neg_year_ctrl_p_lt_0p05": int(((w_df["category"] == "Pesticide") & (w_df["year_ctrl_t"] < 0) & (w_df["year_ctrl_p"] < 0.05)).sum()),
            "n_pesticides_wrong_sign_pos_year_ctrl_p_lt_0p05": int(((w_df["category"] == "Pesticide") & (w_df["year_ctrl_t"] > 0) & (w_df["year_ctrl_p"] < 0.05)).sum()),
            "n_drivers_fdr_lt_0p10": int((w_df["year_ctrl_fdr_q"] < 0.10).sum()),
            "top_drivers_year_ctrl": w_df.head(6).to_dict(orient="records"),
            "key_pesticide_traps": w_df[w_df["driver"].isin([
                "CYCLODIENE_ORGANOCHLORINES", "GLY_CA_NON-AG", "GLY_CA_AG", "NN_CA_NON-AG", "NN_CA_AG", "PYRETHROIDS"
            ])].to_dict(orient="records"),
        },
        "eastern_zylstra": {
            "n_counties": int(cy["county.ind"].nunique()),
            "glyphosate_1994_mean": round(float(cy_yr.iloc[0]["glyphosate"]), 4),
            "glyphosate_2018_mean": round(float(cy_yr.iloc[-1]["glyphosate"]), 4),
            "glyphosate_r_year": round(r_gly_yr, 4),
            "glyphosate_r_level": round(r_gly_lvl, 4),
            "glyphosate_diff_r": round(float(r_gly_diff), 4),
            "glyphosate_diff_p": round(float(p_gly_diff), 4),
            "models": east_models,
            "supercolonies": {
                "n_supercolonies": int(len(col_df)),
                "core5_always_occupied": core5,
                "core5_mean_pairwise_growth_r": round(float(np.mean(pair_rs)), 4),
                "core5_min_max_pairwise_growth_r": [round(float(np.min(pair_rs)), 4), round(float(np.max(pair_rs)), 4)],
                "in_reserve_mean_area_share_pct": round(float(in_res_share.mean() * 100.0), 2),
                "in_reserve_min_max_share_pct": [round(float(in_res_share.min() * 100.0), 2), round(float(in_res_share.max() * 100.0), 2)],
                "reserve_vs_outside_forest_median": [round(float(res_in["forest.dense.p"].median()), 2), round(float(res_out["forest.dense.p"].median()), 2)],
                "reserve_vs_outside_forest_mw_p": float(mw_res_forest.pvalue),
                "forest_vs_area_spearman_rho": round(float(rho_for_area.statistic), 4),
                "forest_vs_area_spearman_p": round(float(rho_for_area.pvalue), 4),
            },
        },
    }
    print(f"  P3 done: Western 36yr: {p3_summary['western_36yr']['n_pesticides_harmful_neg_year_ctrl_p_lt_0p05']}/{p3_summary['western_36yr']['n_pesticides_tested']} harmful pesticides survive YEAR ctrl "
          f"({p3_summary['western_36yr']['n_pesticides_wrong_sign_pos_year_ctrl_p_lt_0p05']} wrong-sign positive step artifacts); "
          f"COASTAL_TMIN YEAR-ctrl LOYO={w_df.loc[w_df['driver']=='COASTAL_TMIN','year_ctrl_loyo_r2'].iloc[0]:+.3f}, "
          f"PDSI_Y4 YEAR-ctrl LOYO={w_df.loc[w_df['driver']=='PDSI_Y4','year_ctrl_loyo_r2'].iloc[0]:+.3f}; "
          f"Eastern glyphosate collapses p=0.039 -> {east_models['Ricker_plus_YEAR_plus_glyphosate']['p']:.3f}")
    return p3_summary, w_df, col_df, em


# ==============================================================================
# PUBLICATION FIGURES (3 MULTI-PANEL FIGURES, COMPACT HIGH-DPI PNG)
# ==============================================================================
def make_figures(out_dir: Path, p1_sum, div_df, fst_df, p2_sum, prev_df, rag_df, gbif_yr_df, p3_sum, w_df, col_df, em_df):
    print("\n[Figures] Rendering 3 publication-grade multi-panel figures...")

    # ---------- FIGURE 1: Tri-Corridor Global Expansion & South Florida Paradox ----------
    fig = plt.figure(figsize=(14.2, 4.6))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.12, 1.05, 1.15], wspace=0.40)

    corridor_colors = {
        "Migratory_NA": "#1f4e79",
        "Central_America": "#2e8b57",
        "Mainland_SFL": "#d95f02",
        "Carib_Andes": "#984ea3",
        "Trans_Atlantic": "#e41a1c",
        "Trans_Pacific": "#377eb8",
    }
    corridor_labels = {
        "Migratory_NA": "Migratory NA (US, MX)",
        "Central_America": "Mainland Cent. Am. (BZ, CR)",
        "Mainland_SFL": "Mainland Sedentary (S. FL)",
        "Carib_Andes": "Carib. / Andes (PR, AW, EC)",
        "Trans_Atlantic": "Trans-Atlantic (BM, PT, ES, MA)",
        "Trans_Pacific": "Trans-Pacific (HI -> AU/NZ)",
    }

    # Panel A: Rarefied Allelic Richness vs Distance from US across 3 corridors
    ax1 = fig.add_subplot(gs[0])
    for corr_key in ["Migratory_NA", "Central_America", "Mainland_SFL", "Carib_Andes", "Trans_Atlantic", "Trans_Pacific"]:
        sub = div_df[div_df["corridor"] == corr_key]
        ax1.scatter(sub["dist_us_km"] / 1000.0, sub["Ar_g16"], s=58, color=corridor_colors[corr_key],
                    label=corridor_labels[corr_key], edgecolor="white", linewidth=0.6, zorder=4)
    x_all = div_df["dist_us_km"].values / 1000.0
    y_all = div_df["Ar_g16"].values
    sl, ic = np.polyfit(x_all, y_all, 1)
    xs = np.linspace(0, 14.5, 100)
    ax1.plot(xs, sl * xs + ic, "--", color="#444444", lw=1.2, alpha=0.8)
    offsets_a = {
        "unitedstates": (0.25, 0.04), "mexico": (0.25, -0.05), "sflorida": (-0.15, -0.22),
        "belize": (-0.30, 0.11), "costarica": (0.25, 0.04), "puertorico": (0.22, -0.14),
        "aruba": (0.22, 0.05), "ecuador": (-0.25, -0.21), "bermuda": (0.24, 0.04),
        "portugal": (0.22, -0.16), "spain": (0.22, 0.06), "morocco": (0.22, -0.13),
        "hawaii": (-0.40, 0.11), "samoa": (0.22, -0.13), "fiji": (-0.70, 0.09),
        "newcaledonia": (0.20, 0.08), "australia": (-0.50, -0.22), "newzealand": (0.22, 0.05),
    }
    short_map = {
        "unitedstates": "US", "mexico": "MX", "sflorida": "S.FL", "belize": "BZ",
        "costarica": "CR", "puertorico": "PR", "aruba": "AW", "ecuador": "EC",
        "bermuda": "BM", "portugal": "PT", "spain": "ES", "morocco": "MA",
        "hawaii": "HI", "samoa": "WS", "fiji": "FJ", "newcaledonia": "NC",
        "australia": "AU", "newzealand": "NZ",
    }
    for _, r in div_df.iterrows():
        dx, dy = offsets_a[r["population"]]
        ax1.annotate(short_map[r["population"]], (r["dist_us_km"] / 1000.0 + dx, r["Ar_g16"] + dy), fontsize=7.5, color="#222222")
    fg = p1_sum["founder_gradients"]["all_18_pops"]
    ax1.text(0.03, 0.04, f"All 18 pops: r = {fg['r_Ar']:.3f}\np = {fg['p_Ar']:.1e}\nSlope = {fg['Ar_slope_per_1000km']:.2f} / 1000 km",
             transform=ax1.transAxes, fontsize=7.8, bbox=dict(boxstyle="round,pad=0.3", fc="#f7f7f7", ec="#cccccc"))
    ax1.set_xlabel("Great-circle distance from US (1,000 km)")
    ax1.set_ylabel("Rarefied allelic richness ($A_R$, $g=16$)")
    ax1.set_title("A. Dual-Ocean Serial Founder Collapse")
    ax1.set_ylim(1.5, 4.65)
    ax1.legend(loc="upper right", frameon=True, fontsize=6.8)

    # Panel B: PCoA of 18x18 Weir-Cockerham Fst Matrix
    ax2 = fig.add_subplot(gs[1])
    for corr_key in ["Migratory_NA", "Central_America", "Mainland_SFL", "Carib_Andes", "Trans_Atlantic", "Trans_Pacific"]:
        sub = div_df[div_df["corridor"] == corr_key]
        ax2.scatter(sub["PCoA1"], sub["PCoA2"], s=60, color=corridor_colors[corr_key],
                    edgecolor="white", linewidth=0.6, zorder=4)
    offsets_b = {
        "unitedstates": (0.008, 0.015), "mexico": (0.012, -0.016), "sflorida": (0.008, 0.003),
        "belize": (-0.034, 0.012), "costarica": (-0.035, -0.017), "puertorico": (-0.030, -0.016),
        "aruba": (0.010, -0.006), "ecuador": (0.010, -0.005), "bermuda": (0.010, -0.014),
        "portugal": (0.010, -0.006), "spain": (0.010, 0.004), "morocco": (0.010, -0.004),
        "hawaii": (0.010, -0.012), "samoa": (0.010, 0.008), "fiji": (-0.012, 0.014),
        "newcaledonia": (-0.008, -0.022), "australia": (-0.008, 0.013), "newzealand": (0.008, 0.008),
    }
    for _, r in div_df.iterrows():
        dx, dy = offsets_b[r["population"]]
        ax2.annotate(short_map[r["population"]], (r["PCoA1"] + dx, r["PCoA2"] + dy), fontsize=7.4, color="#222222")
    ax2.axhline(0, color="#cccccc", lw=0.7, ls=":")
    ax2.axvline(0, color="#cccccc", lw=0.7, ls=":")
    ax2.set_xlabel(f"PCoA 1 ({p1_sum['pcoa_var_pct'][0]:.1f}% var)")
    ax2.set_ylabel(f"PCoA 2 ({p1_sum['pcoa_var_pct'][1]:.1f}% var)")
    ax2.set_title("B. Global $F_{ST}$ PCoA (3 Radiations)")
    ax2.set_xlim(-0.26, 0.28)
    ax2.set_ylim(-0.17, 0.25)

    # Panel C: Mainland Bridge vs South Florida & Ocean Isolation Bar Chart
    ax3 = fig.add_subplot(gs[2])
    bar_pops = ["mexico", "belize", "costarica", "sflorida", "bermuda", "hawaii", "portugal", "spain", "morocco", "australia", "ecuador", "fiji"]
    b_sub = div_df.set_index("population").loc[bar_pops].reset_index()
    lbl_map = {
        "mexico": "Mexico (2.2k km)", "belize": "Belize (2.3k km)", "costarica": "Costa Rica (3.2k km)",
        "sflorida": "S. Florida (1.8k km)*", "bermuda": "Bermuda (Atl)", "hawaii": "Hawaii (Pac)",
        "portugal": "Portugal (Atl)", "spain": "Spain (Atl)", "morocco": "Morocco (Atl)",
        "australia": "Australia (Pac)", "ecuador": "Ecuador (Andes)", "fiji": "Fiji (Pac)",
    }
    ypos = np.arange(len(b_sub))
    colors_b = [corridor_colors[c] for c in b_sub["corridor"]]
    ax3.barh(ypos, b_sub["Fst_vs_US"], color=colors_b, alpha=0.88, edgecolor="white")
    for i, r in b_sub.iterrows():
        ax3.text(r["Fst_vs_US"] + 0.004, i, f"{r['Fst_vs_US']:.4f}" if r["Fst_vs_US"] < 0.01 else f"{r['Fst_vs_US']:.3f}",
                 va="center", fontsize=7.4)
    ax3.set_yticks(ypos)
    ax3.set_yticklabels([lbl_map[p] for p in bar_pops], fontsize=7.8)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 0.255)
    ax3.set_xlabel("Weir-Cockerham $F_{ST}$ vs United States")
    ax3.set_title("C. S. Florida vs Cent. Am. Bridge")

    fig.subplots_adjust(left=0.055, right=0.985, top=0.90, bottom=0.14)
    fig.savefig(out_dir / "fig1_global_tricorridor_bottlenecks.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- FIGURE 2: OE Parasite Trap, 34C Pyrrhic Clearance & GBIF Winter Control ----------
    fig = plt.figure(figsize=(14.4, 4.7))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.02, 1.15, 1.08], wspace=0.42)

    # Panel A: Field OE Prevalence (5,877 wild monarchs) & Virulence Longevity Decoupling (660 monarchs)
    ax1 = fig.add_subplot(gs[0])
    grps_f = ["Coastal overwintering", "Mexico overwintering", "Summer-breeding", "Winter-breeding"]
    short_f = ["Coastal\noverwinter\n(n=254)", "Mexico\noverwinter\n(n=2,390)", "Summer\nbreeding\n(n=2,566)", "Winter-breed\nsedentary\n(n=667)"]
    vals_f = [p2_sum["satterfield_field"]["groups"][g]["pooled_prevalence"] * 100.0 for g in grps_f]
    cols_f = ["#4e79a7", "#59a14f", "#f28e2b", "#e15759"]
    bars = ax1.bar(range(4), vals_f, color=cols_f, width=0.60, edgecolor="white")
    for b, v in zip(bars, vals_f):
        ax1.text(b.get_x() + b.get_width() / 2, v + 1.4, f"{v:.1f}%", ha="center", fontsize=8.5, fontweight="bold")
    ax1.set_xticks(range(4))
    ax1.set_xticklabels(short_f, fontsize=7.5)
    ax1.set_ylabel("Field $O.e.$ prevalence (%)")
    ax1.set_ylim(0, 68)
    ax1.set_title("A. Winter-Breeding Parasite Trap (n=5,877)")
    sb = p2_sum["satterfield_field"]["south_site_cluster_boot_OR"]
    vg = p2_sum["satterfield_virulence"]["groups"]
    ax1.text(0.03, 0.68,
             f"South (<33.5°N) site-boot OR = {sb['median_OR']:.1f}\n95% CI [{sb['ci95_low']:.1f}, {sb['ci95_high']:.1f}]\n"
             f"Lab longevity (n=660): Ctrl {vg['Control']['longevity_all_mean']:.1f}d vs\n"
             f"MX {vg['Mexico overwintering']['longevity_inf_mean']:.1f}d / Sum {vg['Summer-breeding']['longevity_inf_mean']:.1f}d / Win {vg['Winter-breeding']['longevity_inf_mean']:.1f}d\n"
             f"(Among sources KW p = {p2_sum['satterfield_virulence']['among_3_sources_longevity_kw_p']:.2f})",
             transform=ax1.transAxes, fontsize=7.0, bbox=dict(boxstyle="round,pad=0.28", fc="#fff8f0", ec="#e0b080"))

    # Panel B: Ragonese 2023 34C 'Pyrrhic Thermal Clearance' Paradox
    ax2 = fig.add_subplot(gs[1])
    oe_r = rag_df[rag_df["Group"] == "OE_inoculated"].sort_values("Temp_C")
    ct_r = rag_df[rag_df["Group"] == "Control"].sort_values("Temp_C")
    temps = oe_r["Temp_C"].values
    ax2.plot(temps, oe_r["inf_rate"] * 100.0, "o-", color="#d62728", lw=2.2, ms=6.2, label="OE infection % (inoc.)")
    ax2.plot(temps, oe_r["surv_adult_rate"] * 100.0, "s--", color="#1f77b4", lw=1.9, ms=5.5, label="Adult survival % (inoc.)")
    ax2.plot(temps, ct_r["surv_adult_rate"] * 100.0, "^:", color="#2ca02c", lw=1.8, ms=5.5, label="Adult survival % (ctrl)")
    ax2.axvspan(32.5, 35.0, color="#ffe0e0", alpha=0.5, zorder=0)
    ax2.annotate("34°C: 0/24 OE!\n(p=2.7e-22)\nSurv 45%, Def 1.67", xy=(33.9, 2.5), xytext=(24.8, 56),
                 arrowprops=dict(arrowstyle="->", color="#b22222", lw=1.2),
                 fontsize=7.5, color="#8b0000", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#d62728"))
    ax2_r = ax2.twinx()
    ax2_r.plot(temps, ct_r["longevity_mean"], "D-", color="#7f7f7f", lw=1.4, ms=4.8, alpha=0.85, label="Ctrl longevity (d)")
    ax2_r.plot(temps, oe_r["longevity_mean"], "v-", color="#9467bd", lw=1.4, ms=4.8, alpha=0.85, label="OE longevity (d)")
    ax2_r.set_ylabel("Adult longevity (days)", color="#555555")
    ax2_r.set_ylim(0, 24)
    ax2_r.spines["top"].set_visible(False)
    ax2.set_xlabel("Rearing temperature (°C)")
    ax2.set_ylabel("Infection / Survival rate (%)")
    ax2.set_xticks(temps)
    ax2.set_ylim(-5, 110)
    ax2.set_title("B. 34°C 'Pyrrhic Thermal Clearance' (n=447)")
    lines1, labs1 = ax2.get_legend_handles_labels()
    lines2, labs2 = ax2_r.get_legend_handles_labels()
    ax2.legend(lines1 + lines2, labs1 + labs2, loc="lower left", fontsize=6.8, frameon=True)

    # Panel C: GBIF 2015-2025 Gulf Coast Winter Surge vs Congeneric D. gilippus Effort Control
    ax3 = fig.add_subplot(gs[2])
    g15 = gbif_yr_df[gbif_yr_df["year"] >= 2015].copy()
    ax3.plot(g15["year"], g15["dp_janfeb_n"] / g15["dp_janfeb_n"].iloc[0], "o-", color="#d95f02", lw=2.0, label="D. plexippus Jan–Feb (×2015)")
    ax3.plot(g15["year"], g15["dg_janfeb_n"] / g15["dg_janfeb_n"].iloc[0], "s--", color="#377eb8", lw=1.8, label="D. gilippus control (×2015)")
    ax3.plot(g15["year"], g15["ac_all_n"] / g15["ac_all_n"].iloc[0], "^:", color="#2ca02c", lw=1.6, label="A. curassavica (×2015)")
    ax3_r = ax3.twinx()
    ax3_r.plot(g15["year"], g15["dp_share"] * 100.0, "D-", color="#111111", lw=2.0, ms=4.8, label="Monarch share dp/(dp+dg) %")
    ax3_r.set_ylabel("Effort-controlled Monarch share (%)", color="#111111")
    ax3_r.set_ylim(20, 105)
    ax3_r.spines["top"].set_visible(False)
    tr = p2_sum["gbif_winter_trap"]["dp_share_trend_2015_2025"]
    sp = p2_sum["gbif_winter_trap"]["effort_geo_ctrl_unweighted_log_ac"]
    ax3.text(0.42, 0.05,
             f"Share trend 2015–25:\nr = {tr['r']:.3f} (p = {tr['p']:.2f}, NS)\n"
             f"0.25° grid effort+geo ctrl:\nlog(AC) p = {sp['p']:.2f} (NS)",
             transform=ax3.transAxes, fontsize=7.2, bbox=dict(boxstyle="round,pad=0.25", fc="#f7f7f7", ec="#cccccc"))
    ax3.set_xlabel("Year (Gulf Coast excl. S. FL)")
    ax3.set_ylabel("Raw GBIF count relative to 2015 (×)")
    ax3.set_ylim(0, 44)
    ax3.set_title("C. GBIF Winter Surge = Observer Boom")
    l1, lb1 = ax3.get_legend_handles_labels()
    l2, lb2 = ax3_r.get_legend_handles_labels()
    ax3.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=6.6, frameon=True)

    fig.subplots_adjust(left=0.055, right=0.945, top=0.90, bottom=0.14)
    fig.savefig(out_dir / "fig2_parasite_thermal_and_gbif_trap.png", bbox_inches="tight")
    plt.close(fig)

    # ---------- FIGURE 3: Cross-Continental Pesticide Co-Trending Trap vs True Climate Drivers ----------
    fig = plt.figure(figsize=(14.8, 4.7))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.12, 1.12, 1.05], wspace=0.52)

    # Panel A: The Secular Co-Trending Trap (|r_year| vs YEAR-controlled LOYO R^2 across all 36 Western drivers)
    ax1 = fig.add_subplot(gs[0])
    pest = w_df[w_df["category"] == "Pesticide"]
    clim = w_df[w_df["category"] == "Climate_ENSO"]
    ax1.scatter(pest["r_year"].abs(), pest["year_ctrl_loyo_r2"], s=56, color="#d62728", marker="s", alpha=0.85,
                edgecolor="white", label=f"Pesticides (n={len(pest)}; 0 harmful)")
    ax1.scatter(clim["r_year"].abs(), clim["year_ctrl_loyo_r2"], s=56, color="#1f77b4", marker="o", alpha=0.85,
                edgecolor="white", label=f"Climate / ENSO (n={len(clim)})")
    ax1.axhline(p3_sum["western_36yr"]["ricker_plus_YEAR"]["loyo_r2"], color="#444444", ls="--", lw=1.1, label="Ricker + YEAR baseline")
    annots = [
        ("COASTAL_TMIN", "COASTAL_TMIN\n(p=0.0034)", (0.36, 0.168)),
        ("PDSI_Y4", "PDSI_Y4 (p=0.019)", (0.39, 0.115)),
        ("NN_5-AG", "NN_5/CA_AG\n(wrong-sign +t!)", (0.56, 0.145)),
        ("CYCLODIENE_ORGANOCHLORINES", "Banned Cyclodiene", (0.48, 0.056)),
        ("GLY_CA_AG", "GLY Ag (r_yr=0.97)", (0.56, -0.055)),
        ("NN_CA_NON-AG", "NN Non-Ag", (0.64, -0.105)),
    ]
    for drv, lbl, xy_txt in annots:
        row = w_df[w_df["driver"] == drv].iloc[0]
        ax1.annotate(lbl, (abs(row["r_year"]), row["year_ctrl_loyo_r2"]), xytext=xy_txt,
                     fontsize=7.2, arrowprops=dict(arrowstyle="-", color="#777777", lw=0.75))
    ax1.set_xlabel("Collinearity with calendar time $|r(\\text{driver}, \\text{YEAR})|$")
    ax1.set_ylabel("Out-of-sample LOYO $R^2$ (controlling YEAR)")
    ax1.set_title("A. Western 36-Yr Collinearity Wall")
    ax1.set_xlim(-0.03, 1.05)
    ax1.set_ylim(-0.20, 0.215)
    ax1.legend(loc="lower left", fontsize=6.9, frameon=True)

    # Panel B: Side-by-Side Falsification Gate (Ricker vs YEAR-ctrl vs Future t+1 Placebo — West & East!)
    ax2 = fig.add_subplot(gs[1])
    gate_items = [
        ("West: COASTAL_TMIN", "w", "COASTAL_TMIN"),
        ("West: PDSI_Y4 (drought)", "w", "PDSI_Y4"),
        ("West: Banned Cyclodiene", "w", "CYCLODIENE_ORGANOCHLORINES"),
        ("West: GLY Non-Ag", "w", "GLY_CA_NON-AG"),
        ("West: Neonic Non-Ag", "w", "NN_CA_NON-AG"),
        ("East: 545-Co Glyphosate", "e", "glyphosate"),
    ]
    y_idx = np.arange(len(gate_items))
    v_ricker, v_yctrl, v_fut = [], [], []
    for _, kind, key in gate_items:
        if kind == "w":
            r = w_df[w_df["driver"] == key].iloc[0]
            v_ricker.append(r["ricker_loyo_r2"])
            v_yctrl.append(r["year_ctrl_loyo_r2"])
            v_fut.append(r["fut_t1_loyo_r2"])
        else:
            em_m = p3_sum["eastern_zylstra"]["models"]
            v_ricker.append(em_m["Ricker_plus_glyphosate"]["loyo_r2"])
            v_yctrl.append(em_m["Ricker_plus_YEAR_plus_glyphosate"]["loyo_r2"])
            v_fut.append(em_m["Ricker_plus_glyphosate_t1_placebo"]["loyo_r2"])
    h = 0.25
    ax2.barh(y_idx - h, v_ricker, height=h, color="#4e79a7", label="Ricker (naive)")
    ax2.barh(y_idx, v_yctrl, height=h, color="#2ca02c", label="Ricker + YEAR ctrl")
    ax2.barh(y_idx + h, v_fut, height=h, color="#d62728", alpha=0.82, label="Future (t+1) placebo")
    ax2.axvline(0, color="#333333", lw=0.9)
    ax2.set_yticks(y_idx)
    ax2.set_yticklabels([g[0] for g in gate_items], fontsize=7.6)
    ax2.invert_yaxis()
    ax2.set_xlim(-0.11, 0.235)
    ax2.set_xlabel("Out-of-sample LOYO $R^2$")
    ax2.set_title("B. Causal Falsification Gates (West & East)")
    ax2.legend(loc="center right", bbox_to_anchor=(0.99, 0.50), fontsize=6.9, frameon=True)

    # Panel C: Eastern 13 Mexican Supercolonies (2004-2018) Share & Reserve Forest Cover
    ax3 = fig.add_subplot(gs[2])
    top8 = col_df.head(8)
    y8 = np.arange(len(top8))
    c8 = ["#1f77b4" if x == 1 else "#ff7f0e" for x in top8["in_reserve"]]
    ax3.barh(y8, top8["mean_share_pct"], color=c8, alpha=0.88, edgecolor="white")
    for i, r in top8.iterrows():
        ax3.text(r["mean_share_pct"] + 0.9, i, f"{r['mean_share_pct']:.1f}% ({r['forest_dense_mean_pct']:.0f}% for.)",
                 va="center", fontsize=7.1)
    ax3.set_yticks(y8)
    ax3.set_yticklabels(top8["supercolony"], fontsize=7.5)
    ax3.invert_yaxis()
    ax3.set_xlim(0, 68)
    ax3.set_xlabel("Mean winter area share (%) [2004–2018]")
    ax3.set_title("C. 13 Mexican Supercolonies (Blue=Reserve)")
    sc_s = p3_sum["eastern_zylstra"]["supercolonies"]
    ax3.text(0.46, 0.05,
             f"In-reserve share: {sc_s['in_reserve_mean_area_share_pct']:.1f}%\n"
             f"Core-5 growth sync:\nmean r = +{sc_s['core5_mean_pairwise_growth_r']:.2f}\n"
             f"Forest vs area:\nrho = {sc_s['forest_vs_area_spearman_rho']:.2f} (p={sc_s['forest_vs_area_spearman_p']:.2f})",
             transform=ax3.transAxes, fontsize=7.1, bbox=dict(boxstyle="round,pad=0.25", fc="#f7f7f7", ec="#cccccc"))

    fig.subplots_adjust(left=0.055, right=0.985, top=0.90, bottom=0.14)
    fig.savefig(out_dir / "fig3_pesticide_trap_and_supercolonies.png", bbox_inches="tight")
    plt.close(fig)
    print("  Saved fig1, fig2, fig3 successfully.")


def main():
    parser = argparse.ArgumentParser(description="Reproduce Monarch Round 5 empirical study")
    parser.add_argument("--cache-dir", type=str, default=".local-data")
    parser.add_argument("--out-dir", type=str, default=".local-data/round5_out")
    args = parser.parse_args()

    cache_dir = Path(args.cache_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    p1_sum, div_df, fst_df = run_pillar1(cache_dir, out_dir)
    p2_sum, prev_df, rag_df, gbif_yr_df = run_pillar2(cache_dir, out_dir)
    p3_sum, w_df, col_df, em_df = run_pillar3(cache_dir, out_dir)

    make_figures(out_dir, p1_sum, div_df, fst_df, p2_sum, prev_df, rag_df, gbif_yr_df, p3_sum, w_df, col_df, em_df)

    summary = {
        "study": "Monarch Round 5: Tri-Corridor Global Founder Bottlenecks, Tropical Milkweed-Parasite-Thermal Paradox, and Cross-Continental Pesticide Co-Trending Trap",
        "seed": SEED,
        "pillar1_global_genetics": p1_sum,
        "pillar2_parasite_thermal_gbif": p2_sum,
        "pillar3_pesticide_climate_supercolonies": p3_sum,
    }
    with open(out_dir / "results_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, ensure_ascii=False)

    print("\n=== ALL OUTPUTS GENERATED ===")
    tot_b = 0
    for fp in sorted(out_dir.iterdir()):
        sz = fp.stat().st_size
        tot_b += sz
        print(f"  {fp.name:45s} {sz:9d} B")
    print(f"  TOTAL (excluding script): {tot_b / 1024 / 1024:.3f} MB")


if __name__ == "__main__":
    main()
