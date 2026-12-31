#!/usr/bin/env python3
"""
Deterministic end-to-end reproduction pipeline for:
Monarch Butterfly Genetic Panmixia vs. Demographic Decoupling Paradox:
  Pillar 1: Global population genomics (287 monarchs, 11,384 SNPs), Faster-Z founder drift,
            sequence-verified vkg/Col4a1 audit, and ENA-WNA methodological forensics.
  Pillar 2: Individual genotype-phenotype audit (BayesB ecological fallacy, zero-leakage
            5-fold CV GBLUP with exact site+ID matching) & California 182-monarch
            isometric wing-area vs. aspect-ratio aerodynamics paradox.
  Pillar 3: 29-32 year continental demography audit (Xerces 389-grove site-matched panel
            1997-2025 vs. WWF-Mexico 1994-2025), East-West synchrony test, and NASA POWER
            MERRA-2 12-station seasonal climate attribution with LOYO CV & lead-year controls.

All external datasets are fetched from public URLs (timeout=30s) and cached locally under
`.local-data/` (not redistributed in CC BY 4.0 attachments).
"""

import gzip
import hashlib
import json
import os
import re
import sys
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

SEED = 202604
TIMEOUT = 30
UA = "OpenSciLang-Monarch-R4/1.0"

DATA_DIR = Path(".local-data")
DATA_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else DATA_DIR / "out"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SOURCES = {
    "rand_10kgap_snps.txt": (
        "https://raw.githubusercontent.com/hemstrow/F-H_2018/master/data/dadi_inputs/rand_10kgap_snps.txt",
        "Hemstrom et al. (2022) Mol Ecol public GitHub repository (not redistributed)",
    ),
    "ENA_WNA_sliding_window.txt": (
        "https://raw.githubusercontent.com/hemstrow/F-H_2018/master/sliding_window_FST/ENA_WNA_sliding_window.txt",
        "Hemstrom et al. (2022) Mol Ecol public GitHub repository (not redistributed)",
    ),
    "california_monarchs_delD_values.csv": (
        "https://raw.githubusercontent.com/hemstrow/F-H_2018/master/migration_distance/california_monarchs_delD_values.csv",
        "Hemstrom et al. (2022) Mol Ecol public GitHub repository (not redistributed)",
    ),
    "DataMicah20170328.csv": (
        "https://raw.githubusercontent.com/hemstrow/F-H_2018/master/migration_distance/DataMicah20170328%20(1).csv",
        "Hemstrom et al. (2022) Mol Ecol public GitHub repository (not redistributed)",
    ),
    "BayesB_leave_one_out_cv.txt": (
        "https://raw.githubusercontent.com/hemstrow/F-H_2018/master/gp/BayesB_leave_one_out_cv.txt",
        "Hemstrom et al. (2022) Mol Ecol public GitHub repository (not redistributed)",
    ),
    "Dpv3_assembly_report.txt": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/235/995/GCA_000235995.2_Dpv3/GCA_000235995.2_Dpv3_assembly_report.txt",
        "Public Domain (NCBI GenBank GCA_000235995.2)",
    ),
    "Dpv3_feature_table.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/235/995/GCA_000235995.2_Dpv3/GCA_000235995.2_Dpv3_feature_table.txt.gz",
        "Public Domain (NCBI GenBank GCA_000235995.2)",
    ),
    "Monarchs_winter_1994-2018.csv": (
        "https://raw.githubusercontent.com/zipkinlab/Zylstra_etal_2021_NEE/master/Data/Monarchs_winter_1994-2018.csv",
        "Zylstra et al. (2021) Nat Ecol Evol / WWF-Mexico public archive (not redistributed)",
    ),
    "wmc_2025.xlsx": (
        "https://westernmonarchcount.org/wp-content/uploads/2026/12/XercesSociety_WMC_2025Data_ES-MS-LS_7.xlsx",
        "Xerces Society Western Monarch Count (2026) public summary (not redistributed)",
    ),
}

# Official WWF-Mexico / CONANP 2019-2025 overwintering hectares (verified against Monarch Watch Status 54 & 55)
WWF_2019_2025 = {
    2019: 2.83,
    2020: 2.10,
    2021: 2.84,
    2022: 2.21,
    2023: 0.90,
    2024: 1.79,
    2025: 2.93,
}

NASA_STATIONS = {
    "E_TX_Austin":       (30.27, -97.74),
    "E_TX_Dallas":       (32.78, -96.80),
    "E_OK_Tulsa":        (36.15, -95.99),
    "E_IA_DesMoines":    (41.59, -93.62),
    "E_IN_Indianapolis": (39.77, -86.16),
    "E_WI_Madison":      (43.07, -89.40),
    "W_CA_Sacramento":   (38.58, -121.49),
    "W_CA_Fresno":       (36.74, -119.79),
    "W_CA_Monterey":     (36.60, -121.89),
    "W_CA_SantaBarbara": (34.42, -119.70),
    "W_ID_Boise":        (43.62, -116.21),
    "W_NV_Reno":         (39.53, -119.81),
}

POP_COORDS = {
    "ENA": (19.6, -100.3),
    "WNA": (35.1, -120.6),
    "HAW": (21.3, -157.8),
    "GUA": (13.5, 144.8),
    "ROT": (14.1, 145.2),
    "SAI": (15.2, 145.7),
    "QLD": (-27.5, 153.0),
    "NSW": (-33.9, 151.2),
}


def download_all():
    manifest = {}
    for fname, (url, lic) in SOURCES.items():
        p = DATA_DIR / fname
        if not p.exists():
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                data = r.read()
            p.write_bytes(data)
        else:
            data = p.read_bytes()
        manifest[fname] = {
            "url": url,
            "bytes": len(data),
            "sha256": hashlib.sha256(data).hexdigest(),
            "license": lic,
        }

    # Fetch NASA POWER MERRA-2 1994-2025 daily weather
    nasa_path = DATA_DIR / "nasa_power_1994_2025.json"
    if not nasa_path.exists():
        nasa = {}
        for name, (lat, lon) in NASA_STATIONS.items():
            url = (
                f"https://power.larc.nasa.gov/api/temporal/daily/point"
                f"?parameters=T2M,T2M_MAX,PRECTOTCORR,WS50M,WD50M"
                f"&community=AG&longitude={lon}&latitude={lat}"
                f"&start=19940101&end=20251231&format=JSON"
            )
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                nasa[name] = json.loads(r.read().decode("utf-8"))["properties"]["parameter"]
        nasa_path.write_text(json.dumps(nasa), encoding="utf-8")
    nasa_bytes = nasa_path.read_bytes()
    manifest["nasa_power_1994_2025.json"] = {
        "url": "https://power.larc.nasa.gov/api/temporal/daily/point?parameters=T2M,T2M_MAX,PRECTOTCORR,WS50M,WD50M&community=AG&start=19940101&end=20251231&format=JSON",
        "bytes": len(nasa_bytes),
        "sha256": hashlib.sha256(nasa_bytes).hexdigest(),
        "license": "Public Domain (NASA Langley Research Center POWER / MERRA-2)",
    }

    # Verify Monarch Watch official 2025 & 2026 blog pages (confirming 0.90, 1.79, 2.93 ha)
    mw_checks = {}
    for key, url in [
        ("mw_status_54", "https://monarchwatch.org/blog/2025/03/06/monarch-population-status-54/"),
        ("mw_status_55", "https://monarchwatch.org/blog/2026/03/17/monarch-population-status-55/"),
    ]:
        p = DATA_DIR / f"{key}.html"
        if not p.exists():
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                p.write_bytes(r.read())
        raw = p.read_bytes()
        txt = raw.decode("utf-8", errors="replace")
        mw_checks[key] = {
            "url": url,
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "contains_1.79": "1.79" in txt,
            "contains_0.90": "0.90" in txt,
            "contains_2.93": "2.93" in txt,
        }
    manifest["monarch_watch_wwf_checks"] = mw_checks
    return manifest


def haversine_km(lat1, lon1, lat2, lon2):
    r = 6371.0
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = np.radians(lat2 - lat1), np.radians(lon2 - lon1)
    return float(2 * r * np.arcsin(np.sqrt(np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2)))


def hudson_fst_2pop(G1, G2, min_n=4):
    n1 = np.sum(~np.isnan(G1), axis=1).astype(float)
    n2 = np.sum(~np.isnan(G2), axis=1).astype(float)
    m = (n1 >= min_n) & (n2 >= min_n)
    p1 = np.nanmean(G1[m], axis=1) / 2.0
    p2 = np.nanmean(G2[m], axis=1) / 2.0
    n1, n2 = n1[m], n2[m]
    num = (p1 - p2) ** 2 - (p1 * (1 - p1)) / (2 * n1 - 1) - (p2 * (1 - p2)) / (2 * n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    v = den > 0
    return float(np.sum(num[v]) / np.sum(den[v])), int(v.sum())


def wc_fst_2pop(G1, G2, min_n=4):
    n1 = np.sum(~np.isnan(G1), axis=1).astype(float)
    n2 = np.sum(~np.isnan(G2), axis=1).astype(float)
    m = (n1 >= min_n) & (n2 >= min_n)
    G1m, G2m, n1, n2 = G1[m], G2[m], n1[m], n2[m]
    p1 = np.nanmean(G1m, axis=1) / 2.0
    p2 = np.nanmean(G2m, axis=1) / 2.0
    h1 = np.nanmean(G1m == 1.0, axis=1)
    h2 = np.nanmean(G2m == 1.0, axis=1)
    nb = (n1 + n2) / 2.0
    nc = 2.0 * nb - (n1 ** 2 + n2 ** 2) / (2.0 * nb)
    pb = (n1 * p1 + n2 * p2) / (2.0 * nb)
    s2 = (n1 * (p1 - pb) ** 2 + n2 * (p2 - pb) ** 2) / nb
    hb = (n1 * h1 + n2 * h2) / (2.0 * nb)
    a = (nb / nc) * (s2 - (1.0 / (nb - 1.0)) * (pb * (1.0 - pb) - 0.5 * s2 - 0.25 * hb))
    b = (nb / (nb - 1.0)) * (pb * (1.0 - pb) - 0.5 * s2 - ((2.0 * nb - 1.0) / (4.0 * nb)) * hb)
    c = 0.5 * hb
    den = a + b + c
    v = den > 0
    fst_glob = float(np.sum(a[v]) / np.sum(den[v]))
    fst_snp = np.full(G1.shape[0], np.nan)
    idx_m = np.where(m)[0][v]
    fst_snp[idx_m] = a[v] / den[v]
    return fst_glob, int(v.sum()), fst_snp


def ols_fit(X, y):
    Xm = np.column_stack([np.ones(len(y)), X])
    b, _, _, _ = np.linalg.lstsq(Xm, y, rcond=None)
    res = y - Xm @ b
    dof = len(y) - Xm.shape[1]
    s2 = float(np.sum(res ** 2) / dof)
    se = np.sqrt(np.diag(s2 * np.linalg.inv(Xm.T @ Xm)))
    t = b / se
    p = 2.0 * stats.t.sf(np.abs(t), dof)
    r2 = float(1.0 - np.sum(res ** 2) / np.sum((y - y.mean()) ** 2))
    # Leave-one-out CV R2
    preds = np.zeros(len(y))
    for i in range(len(y)):
        tr = np.arange(len(y)) != i
        bi, _, _, _ = np.linalg.lstsq(Xm[tr], y[tr], rcond=None)
        preds[i] = float(Xm[i] @ bi)
    loyo_r2 = float(1.0 - np.sum((y - preds) ** 2) / np.sum((y - y.mean()) ** 2))
    return {"beta": b, "se": se, "t": t, "p": p, "r2": r2, "loyo_r2": loyo_r2, "dof": int(dof), "preds": preds}


def repeated_kfold_gblup(X, y, k=5, n_rep=50, lam=0.5, seed=SEED):
    n = len(y)
    y = np.asarray(y, dtype=float)
    rs, r2s = [], []
    all_preds = np.zeros((n_rep, n))
    for rep in range(n_rep):
        order = np.random.default_rng(seed + rep).permutation(n)
        folds = np.array_split(order, k)
        preds = np.zeros(n)
        for f in folds:
            tr = np.setdiff1d(np.arange(n), f)
            Xtr, Xte = X[tr].copy(), X[f].copy()
            mu = np.nanmean(Xtr, axis=0)
            sd = np.nanstd(Xtr, axis=0)
            sd[sd < 1e-6] = 1.0
            for arr in (Xtr, Xte):
                nan_i = np.where(np.isnan(arr))
                arr[nan_i] = np.take(mu, nan_i[1])
            Ztr = (Xtr - mu) / sd
            Zte = (Xte - mu) / sd
            Ktr = (Ztr @ Ztr.T) / Ztr.shape[1]
            Kte = (Zte @ Ztr.T) / Ztr.shape[1]
            ym = y[tr].mean()
            alpha = np.linalg.solve(Ktr + lam * np.eye(len(tr)), y[tr] - ym)
            preds[f] = ym + Kte @ alpha
        all_preds[rep] = preds
        rs.append(float(stats.pearsonr(y, preds)[0]))
        r2s.append(float(1.0 - np.sum((y - preds) ** 2) / np.sum((y - y.mean()) ** 2)))
    return {
        "r_mean": float(np.mean(rs)),
        "r_sd": float(np.std(rs)),
        "r2_mean": float(np.mean(r2s)),
        "r2_sd": float(np.std(r2s)),
        "mean_pred": all_preds.mean(axis=0),
    }


def load_genotypes():
    with open(DATA_DIR / "rand_10kgap_snps.txt", encoding="utf-8") as f:
        hdr = f.readline().strip().split("\t")
        inds = np.array(hdr[2:])
        n_ind = len(inds)
        scfs, poss, rows = [], [], []
        for line in f:
            parts = line.rstrip("\n").split("\t")
            scfs.append(parts[0])
            poss.append(int(parts[1]))
            gts = parts[2:]
            alleles = sorted({c for g in gts if g != "NN" and len(g) == 2 for c in g})
            if len(alleles) != 2:
                rows.append(np.full(n_ind, np.nan, dtype=np.float32))
                continue
            a0, a1 = alleles
            row = np.full(n_ind, np.nan, dtype=np.float32)
            for j, g in enumerate(gts):
                if g == a0 + a0:
                    row[j] = 0.0
                elif g == a0 + a1 or g == a1 + a0:
                    row[j] = 1.0
                elif g == a1 + a1:
                    row[j] = 2.0
            rows.append(row)
    G = np.vstack(rows)
    pops = np.array(["ENA" if s.startswith("NAM_Mexico") else ("WNA" if s.startswith("NAM_") else s.split("_")[0]) for s in inds])
    return G, np.array(scfs), np.array(poss), inds, pops


def match_ca_sample(ca_seq_df, ind_name):
    """Exact site + sampleID match to Sequenced? == 1 rows in california_monarchs_delD_values.csv."""
    m = re.match(r"NAM_([A-Za-z]+?)(\d+)$", ind_name)
    if not m:
        return None
    site_tok, num = m.group(1).lower(), int(m.group(2))
    sub = ca_seq_df[ca_seq_df["sampleID"] == num]
    if len(sub) == 0:
        return None
    for _, row in sub.iterrows():
        st = str(row["site"]).lower()
        if (
            site_tok[:4] in st
            or (site_tok.startswith("goleta") and "ellwood" in st)
            or (site_tok.startswith("scligh") and "light" in st)
        ):
            return row
    return None


def run_pillar1_genomics(G, scfs, poss, inds, pops):
    rng = np.random.default_rng(SEED)
    ind_cr = np.mean(~np.isnan(G), axis=0)
    keep = ind_cr >= 0.5
    good_pops = ["ENA", "WNA", "HAW", "GUA", "ROT", "SAI", "QLD", "NSW"]
    pop_idx = {p: np.where((pops == p) & keep)[0] for p in good_pops}

    # 1. ENA vs WNA methodological forensics (Hudson vs WC vs Zero-missingness WC)
    ena_all = np.where(pops == "ENA")[0]
    wna_all = np.where(pops == "WNA")[0]
    hud_ew, hud_n = hudson_fst_2pop(G[:, ena_all], G[:, wna_all])
    both_all = np.concatenate([ena_all, wna_all])
    hud_perms = []
    for _ in range(200):
        pm = rng.permutation(both_all)
        hud_perms.append(hudson_fst_2pop(G[:, pm[: len(ena_all)]], G[:, pm[len(ena_all) :]])[0])
    hud_perms = np.array(hud_perms)

    wc_cr50, wc_cr50_n, snp_ew = wc_fst_2pop(G[:, pop_idx["ENA"]], G[:, pop_idx["WNA"]])

    ena_hi = np.where((pops == "ENA") & (ind_cr >= 0.85))[0]
    wna_hi = np.where((pops == "WNA") & (ind_cr >= 0.85))[0]
    both_hi = np.concatenate([ena_hi, wna_hi])
    comp_mask = np.all(~np.isnan(G[:, both_hi]), axis=1)
    G_comp = G[comp_mask][:, both_hi]
    poly_c = np.var(G_comp, axis=1) > 0
    G_comp = G_comp[poly_c]
    wc_zero, wc_zero_n, _ = wc_fst_2pop(G_comp[:, : len(ena_hi)], G_comp[:, len(ena_hi) :])
    wc_zero_perms = []
    for _ in range(500):
        pm = rng.permutation(G_comp.shape[1])
        wc_zero_perms.append(wc_fst_2pop(G_comp[:, pm[: len(ena_hi)]], G_comp[:, pm[len(ena_hi) :]])[0])
    wc_zero_perms = np.array(wc_zero_perms)

    # 2. Exact sex matching & empirical discovery of Z-linked scaffolds
    mx = pd.read_csv(DATA_DIR / "DataMicah20170328.csv")
    ca = pd.read_csv(DATA_DIR / "california_monarchs_delD_values.csv")
    ca_seq = ca[ca["Sequenced?"] == 1].copy()
    mx_sex = mx.set_index("No")["Sex"].to_dict()

    z1_mask = scfs == "DPSCF300001"
    sex_records = []
    for i in both_hi:
        s = inds[i]
        if s.startswith("NAM_Mexico"):
            lab_sex = mx_sex.get(int(s.replace("NAM_Mexico", "")), "?")
        else:
            row = match_ca_sample(ca_seq, s)
            lab_sex = str(row["sex"]) if row is not None else "?"
        ho_z1 = float(np.nanmean(G[z1_mask, i] == 1.0))
        gen_sex = "M" if ho_z1 >= 0.025 else "F"
        sex_records.append({"ind": s, "pop": pops[i], "labeled_sex": lab_sex, "genetic_sex": gen_sex, "ho_DPSCF300001": ho_z1})
    sex_df = pd.DataFrame(sex_records)
    sex_discrep = sex_df[sex_df["labeled_sex"] != sex_df["genetic_sex"]]

    gen_m = (sex_df["genetic_sex"] == "M").values
    gen_f = (sex_df["genetic_sex"] == "F").values

    z_scaffolds = []
    for sc in np.unique(scfs):
        sm = scfs == sc
        if sm.sum() >= 5:
            hm = float(np.nanmean(G[sm][:, both_hi[gen_m]] == 1.0))
            hf = float(np.nanmean(G[sm][:, both_hi[gen_f]] == 1.0))
            if hm > 0.03 and hf < 0.25 * hm:
                z_scaffolds.append({"scaffold": sc, "n_snps": int(sm.sum()), "male_Ho": hm, "female_Ho": hf})
    z_set = {x["scaffold"] for x in z_scaffolds}
    is_z = np.isin(scfs, list(z_set))

    # Verify Ho on ALL 606 Z-linked SNPs for the 2 discrepant Mexico samples
    discrep_details = []
    for _, r in sex_discrep.iterrows():
        j = int(np.where(inds == r["ind"])[0][0])
        called_z = int(np.sum(~np.isnan(G[is_z, j])))
        het_z = int(np.sum(G[is_z, j] == 1.0))
        ho_auto = float(np.nanmean(G[~is_z, j] == 1.0))
        discrep_details.append({
            "ind": r["ind"],
            "labeled_sex": r["labeled_sex"],
            "genetic_sex": r["genetic_sex"],
            "z_called": called_z,
            "z_hets": het_z,
            "auto_Ho": ho_auto,
        })

    # 3. Faster-Z founder-drift test across all 3 Pacific clades + ENA vs WNA negative control
    nam_all = np.concatenate([pop_idx["ENA"], pop_idx["WNA"]])
    haw_all = pop_idx["HAW"]
    mar_all = np.concatenate([pop_idx["GUA"], pop_idx["ROT"], pop_idx["SAI"]])
    aus_all = np.concatenate([pop_idx["QLD"], pop_idx["NSW"]])
    pac_all = np.concatenate([haw_all, mar_all, aus_all])

    faster_z_rows = []
    clade_pairs = [
        ("ENA vs WNA (Neg. Control)", pop_idx["ENA"], pop_idx["WNA"]),
        ("NAM vs HAW", nam_all, haw_all),
        ("NAM vs MAR (GUA+ROT+SAI)", nam_all, mar_all),
        ("NAM vs AUS (QLD+NSW)", nam_all, aus_all),
        ("NAM vs ALL_PAC", nam_all, pac_all),
    ]
    snp_fsts = {}
    for label, p1, p2 in clade_pairs:
        f_all, n_all, s_all = wc_fst_2pop(G[:, p1], G[:, p2])
        f_z, n_z, s_z = wc_fst_2pop(G[is_z][:, p1], G[is_z][:, p2])
        f_a, n_a, s_a = wc_fst_2pop(G[~is_z][:, p1], G[~is_z][:, p2])
        _, pu = stats.mannwhitneyu(s_z[~np.isnan(s_z)], s_a[~np.isnan(s_a)])
        faster_z_rows.append({
            "comparison": label,
            "fst_all": f_all,
            "fst_Z": f_z,
            "n_snps_Z": n_z,
            "fst_auto": f_a,
            "n_snps_auto": n_a,
            "ratio_Z_to_auto": float(f_z / f_a) if abs(f_a) > 1e-3 else np.nan,
            "mw_p": float(pu),
        })
        snp_fsts[label] = s_all

    # 4. Pairwise Fst matrix + Rarefied (n=4 diploids, 100 reps) diversity + PCA on 8 good pops
    shared_mask = np.ones(G.shape[0], dtype=bool)
    for p in good_pops:
        shared_mask &= np.sum(~np.isnan(G[:, pop_idx[p]]), axis=1) >= 4
    n_shared = int(shared_mask.sum())

    pop_div_rows = []
    for p in good_pops:
        idx = pop_idx[p]
        sub = G[shared_mask][:, idx]
        rep_he, rep_poly = [], []
        for _ in range(100):
            chosen = rng.choice(sub.shape[1], size=4, replace=False)
            s4 = sub[:, chosen]
            ok = ~np.any(np.isnan(s4), axis=1)
            s4 = s4[ok]
            ph = np.mean(s4, axis=1) / 2.0
            rep_he.append(float(np.mean((8.0 / 7.0) * 2.0 * ph * (1.0 - ph))))
            rep_poly.append(float(np.mean((ph > 0) & (ph < 1))))
        d_wna = haversine_km(POP_COORDS["WNA"][0], POP_COORDS["WNA"][1], POP_COORDS[p][0], POP_COORDS[p][1])
        fst_to_ena, _, _ = wc_fst_2pop(G[:, pop_idx["ENA"]], G[:, idx]) if p != "ENA" else (0.0, 0, None)
        pop_div_rows.append({
            "pop": p,
            "n_ind_CR50": int(len(idx)),
            "dist_from_WNA_km": round(d_wna, 1),
            "rarefied_He_mean": float(np.mean(rep_he)),
            "rarefied_He_sd": float(np.std(rep_he)),
            "rarefied_poly_mean": float(np.mean(rep_poly)),
            "rarefied_poly_sd": float(np.std(rep_poly)),
            "wc_fst_vs_ENA": float(fst_to_ena),
        })
    pop_div_df = pd.DataFrame(pop_div_rows)
    r_poly_dist, p_poly_dist = stats.pearsonr(pop_div_df["dist_from_WNA_km"], pop_div_df["rarefied_poly_mean"])
    r_he_dist, p_he_dist = stats.pearsonr(pop_div_df["dist_from_WNA_km"], pop_div_df["rarefied_He_mean"])

    # PCA across all 148 CR>=0.5 individuals in the 8 good populations on shared SNPs
    all_good_idx = np.concatenate([pop_idx[p] for p in good_pops])
    all_good_pops = np.concatenate([[p] * len(pop_idx[p]) for p in good_pops])
    X_pca = G[shared_mask][:, all_good_idx].T.copy()
    mu_p = np.nanmean(X_pca, axis=0)
    sd_p = np.nanstd(X_pca, axis=0)
    keep_p = sd_p > 1e-4
    X_pca = X_pca[:, keep_p]
    mu_p, sd_p = mu_p[keep_p], sd_p[keep_p]
    nan_i = np.where(np.isnan(X_pca))
    X_pca[nan_i] = np.take(mu_p, nan_i[1])
    Z_pca = (X_pca - mu_p) / sd_p
    U, S, _ = np.linalg.svd(Z_pca, full_matrices=False)
    var_exp = (S ** 2) / np.sum(S ** 2)
    pca_df = pd.DataFrame({
        "ind": inds[all_good_idx],
        "pop": all_good_pops,
        "PC1": U[:, 0] * S[0],
        "PC2": U[:, 1] * S[1],
    })

    # 5. Candidate gene scaffolds audit (Zhan et al. 2014 vkg/Col4a1 + clock/Z genes)
    # Stratified separately by Z vs Autosome percentiles!
    s_np = snp_fsts["NAM vs ALL_PAC"]
    s_nh = snp_fsts["NAM vs HAW"]
    s_nm = snp_fsts["NAM vs MAR (GUA+ROT+SAI)"]
    s_na = snp_fsts["NAM vs AUS (QLD+NSW)"]
    snp_tbl = pd.DataFrame({
        "scf": scfs, "pos": poss, "is_Z": is_z,
        "fst_ew": snp_ew, "fst_nh": s_nh, "fst_nm": s_nm, "fst_na": s_na, "fst_np": s_np,
    })
    snp_tbl["pct_all_np"] = snp_tbl["fst_np"].rank(pct=True)
    # Stratified percentile within Z or Autosome!
    snp_tbl["pct_strat_np"] = np.nan
    for zflag in [False, True]:
        m = snp_tbl["is_Z"] == zflag
        snp_tbl.loc[m, "pct_strat_np"] = snp_tbl.loc[m, "fst_np"].rank(pct=True)

    cand_defs = [
        ("vkg/Col4a1 (Chr2)", "DPSCF300190", 195287, 225696),
        ("neo-Z / Met2 (ChrZ)", "DPSCF300001", 5749363, 5788676),
        ("per (ChrZ)", "DPSCF300005", 951411, 967377),
        ("cyc (ChrZ)", "DPSCF300068", 190357, 198698),
        ("tim (Auto)", "DPSCF300014", 142120, 150245),
        ("cry1 (Chr8)", "DPSCF300027", 450932, 456815),
        ("cry2 (Chr3)", "DPSCF300282", 74490, 79586),
        ("vrille (Auto)", "DPSCF300052", 257767, 259294),
    ]
    cand_rows = []
    for cname, scf, st, en in cand_defs:
        sub = snp_tbl[snp_tbl["scf"] == scf]
        near = sub[(sub["pos"] >= st - 25000) & (sub["pos"] <= en + 25000)]
        cand_rows.append({
            "gene": cname,
            "scaffold": scf,
            "is_Z": bool(scf in z_set),
            "n_snps_scf": int(len(sub)),
            "n_snps_25kb": int(len(near)),
            "mean_fst_np": float(sub["fst_np"].mean()),
            "max_fst_np": float(sub["fst_np"].max()),
            "max_pct_global": float(sub["pct_all_np"].max()),
            "max_pct_stratified": float(sub["pct_strat_np"].max()),
            "mean_fst_ew": float(sub["fst_ew"].mean()),
        })

    # 6. ENA_WNA_sliding_window.txt duplicate-row forensics
    sw = pd.read_csv(DATA_DIR / "ENA_WNA_sliding_window.txt", sep="\t")
    dup_mask = sw.duplicated(subset=["midPos", "Nsites", "Fst"], keep=False)
    sw_forensics = {
        "total_rows": int(len(sw)),
        "unique_scaffolds": int(sw["chr"].nunique()),
        "unique_windows": int(sw.drop_duplicates(subset=["midPos", "Nsites", "Fst"]).shape[0]),
        "exact_duplicate_rows": int(dup_mask.sum()),
        "duplicate_pct": float(dup_mask.mean() * 100.0),
        "mean_fst": float(sw["Fst"].mean()),
        "median_fst": float(sw["Fst"].median()),
        "max_fst": float(sw["Fst"].max()),
        "top50_duplicate_count": int(sw.sort_values("Fst", ascending=False).head(50).duplicated(subset=["midPos", "Nsites", "Fst"], keep=False).sum()),
    }

    # 7. Repeated 50-seed 5-fold CV GBLUP for ENA vs WNA on 100%-complete SNPs
    y_ew = np.array([1.0] * len(ena_hi) + [0.0] * len(wna_hi))
    X_comp = G_comp.T
    no_sib = np.array([inds[i] != "NAM_Moran7" for i in both_hi])
    cv_ew_all = repeated_kfold_gblup(X_comp, y_ew, k=5, n_rep=50, lam=0.5)
    cv_ew_nosib = repeated_kfold_gblup(X_comp[no_sib], y_ew[no_sib], k=5, n_rep=50, lam=0.5)
    cv_ew_m = repeated_kfold_gblup(X_comp[gen_m], y_ew[gen_m], k=5, n_rep=50, lam=0.5)
    cv_ew_f = repeated_kfold_gblup(X_comp[gen_f], y_ew[gen_f], k=5, n_rep=50, lam=0.5)
    cr_ew_r, cr_ew_p = stats.pearsonr(ind_cr[both_all], np.array([1.0] * len(ena_all) + [0.0] * len(wna_all)))

    return {
        "ena_wna_forensics": {
            "hudson_all_fst": hud_ew,
            "hudson_all_snps": hud_n,
            "hudson_perm_mean": float(hud_perms.mean()),
            "hudson_perm_sd": float(hud_perms.std()),
            "hudson_perm_p": float((np.sum(hud_perms >= hud_ew) + 1) / (len(hud_perms) + 1)),
            "wc_cr50_fst": wc_cr50,
            "wc_cr50_snps": wc_cr50_n,
            "call_rate_ena_all": float(ind_cr[ena_all].mean()),
            "call_rate_wna_all": float(ind_cr[wna_all].mean()),
            "call_rate_vs_pop_r": float(cr_ew_r),
            "call_rate_vs_pop_p": float(cr_ew_p),
            "zero_missing_n_ena": int(len(ena_hi)),
            "zero_missing_n_wna": int(len(wna_hi)),
            "zero_missing_snps": wc_zero_n,
            "zero_missing_ho_ena": float(np.mean(G_comp[:, : len(ena_hi)] == 1.0)),
            "zero_missing_ho_wna": float(np.mean(G_comp[:, len(ena_hi) :] == 1.0)),
            "zero_missing_wc_fst": wc_zero,
            "zero_missing_perm_mean": float(wc_zero_perms.mean()),
            "zero_missing_perm_sd": float(wc_zero_perms.std()),
            "zero_missing_perm_p": float((np.sum(wc_zero_perms >= wc_zero) + 1) / (len(wc_zero_perms) + 1)),
            "gblup_50seed_all_r2": [cv_ew_all["r2_mean"], cv_ew_all["r2_sd"]],
            "gblup_50seed_nosib_r2": [cv_ew_nosib["r2_mean"], cv_ew_nosib["r2_sd"]],
            "gblup_50seed_males_r2": [cv_ew_m["r2_mean"], cv_ew_m["r2_sd"]],
            "gblup_50seed_females_r2": [cv_ew_f["r2_mean"], cv_ew_f["r2_sd"]],
        },
        "z_scaffolds": z_scaffolds,
        "n_z_snps": int(is_z.sum()),
        "n_auto_snps": int((~is_z).sum()),
        "sex_discrepancies": discrep_details,
        "faster_z": faster_z_rows,
        "rarefied_diversity": pop_div_rows,
        "n_shared_snps_8pops": n_shared,
        "founder_poly_corr": {"r": float(r_poly_dist), "p": float(p_poly_dist)},
        "founder_he_corr": {"r": float(r_he_dist), "p": float(p_he_dist)},
        "candidate_genes": cand_rows,
        "vkg_scaffold_snps": snp_tbl[snp_tbl["scf"] == "DPSCF300190"][["pos", "fst_nh", "fst_nm", "fst_na", "fst_np", "fst_ew", "pct_strat_np"]].to_dict(orient="records"),
        "sliding_window_forensics": sw_forensics,
        "pca_var_exp": [float(var_exp[0]), float(var_exp[1])],
        "_pca_df": pca_df,
        "_pop_div_df": pop_div_df,
        "_faster_z_df": pd.DataFrame(faster_z_rows),
    }


def run_pillar2_phenotypes(G, scfs, poss, inds):
    rng = np.random.default_rng(SEED + 1)
    mx = pd.read_csv(DATA_DIR / "DataMicah20170328.csv")
    ca = pd.read_csv(DATA_DIR / "california_monarchs_delD_values.csv")
    bb = pd.read_csv(DATA_DIR / "BayesB_leave_one_out_cv.txt", sep=r"\s+", header=None, names=["rep", "idx", "obs", "pred", "r_fold"])

    # 1. Forensics of BayesB_leave_one_out_cv.txt
    bb_200 = bb[bb["obs"] == 200.0]
    bb_1000 = bb[bb["obs"] == 1000.0]
    bb_mx = bb[(bb["obs"] != 200.0) & (bb["obs"] != 1000.0)]
    r_all, p_all = stats.pearsonr(bb["obs"], bb["pred"])
    rho_all, prho_all = stats.spearmanr(bb["obs"], bb["pred"])
    r_mx, p_mx = stats.pearsonr(bb_mx["obs"], bb_mx["pred"])
    rho_mx, prho_mx = stats.spearmanr(bb_mx["obs"], bb_mx["pred"])
    # Check outlier leverage in BayesB Mexico predictions
    bb_mx_no_out = bb_mx[bb_mx["pred"] < 1500]
    r_mx_no, p_mx_no = stats.pearsonr(bb_mx_no_out["obs"], bb_mx_no_out["pred"])

    # 2. Exact site+ID matched 5-fold CV GBLUP (50 seeds + 200 label-permutation controls)
    for c in ["delD", "MLength", "MWidth", "MArea", "aspectratio", "roundness", " body mass"]:
        ca[c] = pd.to_numeric(ca[c], errors="coerce")
    ca_seq = ca[ca["Sequenced?"] == 1].copy()

    mx_map = mx.set_index("No")["dist.centroid.km_max"].to_dict()
    mx_idx, mx_y = [], []
    ca_idx, ca_d, ca_area, ca_len = [], [], [], []
    for j, s in enumerate(inds):
        if s.startswith("NAM_Mexico"):
            num = int(s.replace("NAM_Mexico", ""))
            if num in mx_map:
                mx_idx.append(j)
                mx_y.append(float(mx_map[num]))
        elif s.startswith("NAM_") and not s.startswith("NAM_M9"):
            row = match_ca_sample(ca_seq, s)
            if row is not None:
                ca_idx.append(j)
                ca_d.append(float(row["delD"]))
                ca_area.append(float(row["MArea"]))
                ca_len.append(float(row["MLength"]))

    gblup_results = {}
    gwas_results = {}
    for label, idxs, y_vec in [
        ("Mexico_dist_km", mx_idx, np.array(mx_y)),
        ("CA_delD", ca_idx, np.array(ca_d)),
        ("CA_WingArea", ca_idx, np.array(ca_area)),
        ("CA_WingLength", ca_idx, np.array(ca_len)),
    ]:
        X = G[:, idxs].T
        ks = (np.mean(~np.isnan(X), axis=0) >= 0.8) & (np.nanvar(X, axis=0) > 1e-4)
        Xf = X[:, ks]
        cv = repeated_kfold_gblup(Xf, y_vec, k=5, n_rep=50, lam=1.0, seed=SEED)
        # 200-permutation null (single deterministic 5-fold split per permutation)
        null_r2 = []
        for pm_i in range(200):
            yp = rng.permutation(y_vec)
            null_r2.append(repeated_kfold_gblup(Xf, yp, k=5, n_rep=1, lam=1.0, seed=SEED + 1000 + pm_i)["r2_mean"])
        null_r2 = np.array(null_r2)
        gblup_results[label] = {
            "n_ind": int(len(y_vec)),
            "n_snps": int(Xf.shape[1]),
            "cv_r_mean": cv["r_mean"],
            "cv_r_sd": cv["r_sd"],
            "cv_r2_mean": cv["r2_mean"],
            "cv_r2_sd": cv["r2_sd"],
            "perm_null_r2_mean": float(null_r2.mean()),
            "perm_p": float((np.sum(null_r2 >= cv["r2_mean"]) + 1) / (len(null_r2) + 1)),
        }
        # Single-SNP GWAS
        pvals = []
        for k in range(G.shape[0]):
            xk = G[k, idxs]
            m = ~np.isnan(xk)
            if m.sum() >= 25 and np.std(xk[m]) > 0.1:
                _, pv = stats.pearsonr(xk[m], y_vec[m])
                pvals.append((float(pv), str(scfs[k]), int(poss[k])))
        pvals.sort()
        bonf = 0.05 / len(pvals)
        lam_gc = float(np.median(stats.chi2.isf([x[0] for x in pvals], 1)) / stats.chi2.ppf(0.5, 1))
        gwas_results[label] = {
            "n_snps": int(len(pvals)),
            "bonferroni_alpha": float(bonf),
            "n_bonf_hits": int(sum(1 for x in pvals if x[0] < bonf)),
            "lambda_GC": lam_gc,
            "min_p": pvals[0][0],
            "top_snp": f"{pvals[0][1]}:{pvals[0][2]}",
        }

    # 3. California 182-monarch Wing Size vs Shape Aerodynamics Paradox (OLS + 1,000 permutations)
    def run_ca_ols(y_col, x_num, x_cat):
        sub = ca.dropna(subset=[y_col] + x_num + x_cat).copy()
        cols = x_num[:]
        X_list = [sub[c].values.astype(float) for c in x_num]
        for c in x_cat:
            for v in sorted(sub[c].unique())[1:]:
                cols.append(f"{c}={v}")
                X_list.append((sub[c].values == v).astype(float))
        Xm = np.column_stack(X_list)
        ym = sub[y_col].values.astype(float)
        fit = ols_fit(Xm, ym)
        # 1,000 permutations of delD (index 0 in Xm) within site*year*sex strata? Or unrestricted Freedman-Lane
        obs_t = float(fit["t"][1])
        # Freedman-Lane residual permutation under reduced model (covariates only)
        X_red = np.column_stack([np.ones(len(ym)), Xm[:, 1:]])
        b_red, _, _, _ = np.linalg.lstsq(X_red, ym, rcond=None)
        yhat_red = X_red @ b_red
        e_red = ym - yhat_red
        X_full = np.column_stack([np.ones(len(ym)), Xm])
        XtX_inv = np.linalg.inv(X_full.T @ X_full)
        t_perms = np.zeros(1000)
        for pi in range(1000):
            yp = yhat_red + rng.permutation(e_red)
            bp = XtX_inv @ (X_full.T @ yp)
            rp = yp - X_full @ bp
            s2p = np.sum(rp ** 2) / fit["dof"]
            t_perms[pi] = bp[1] / np.sqrt(s2p * XtX_inv[1, 1])
        p_perm = float((np.sum(np.abs(t_perms) >= abs(obs_t)) + 1) / 1001.0)
        r_bi, p_bi = stats.pearsonr(sub["delD"], ym)
        return {
            "trait": y_col,
            "n": int(len(sub)),
            "dof": fit["dof"],
            "bivariate_r": float(r_bi),
            "bivariate_p": float(p_bi),
            "beta_delD": float(fit["beta"][1]),
            "se_delD": float(fit["se"][1]),
            "t_delD": obs_t,
            "p_delD": float(fit["p"][1]),
            "p_perm_1000": p_perm,
            "r2_full": fit["r2"],
        }

    aero_rows = []
    for trait in ["MArea", "MLength", "MWidth", "aspectratio", "roundness"]:
        aero_rows.append(run_ca_ols(trait, ["delD"], ["sex", "site", "year"]))
    aero_mass_adj = run_ca_ols("MArea", ["delD", " body mass"], ["sex", "site", "year"])
    aero_allom = run_ca_ols("aspectratio", ["delD", "MArea"], ["sex", "site", "year"])

    return {
        "bayesb_forensics": {
            "n_total": int(len(bb)),
            "n_dummy_200": int(len(bb_200)),
            "mean_pred_200": float(bb_200["pred"].mean()),
            "n_dummy_1000": int(len(bb_1000)),
            "mean_pred_1000": float(bb_1000["pred"].mean()),
            "n_mexico_cont": int(len(bb_mx)),
            "mean_pred_mexico": float(bb_mx["pred"].mean()),
            "pooled_r": float(r_all),
            "pooled_p": float(p_all),
            "pooled_rho": float(rho_all),
            "pooled_rho_p": float(prho_all),
            "within_mexico_r": float(r_mx),
            "within_mexico_p": float(p_mx),
            "within_mexico_rho": float(rho_mx),
            "within_mexico_rho_p": float(prho_mx),
            "within_mexico_no_outlier_r": float(r_mx_no),
            "within_mexico_no_outlier_p": float(p_mx_no),
        },
        "gblup_5fold_50seed": gblup_results,
        "gwas_summary": gwas_results,
        "ca_aerodynamics": aero_rows,
        "ca_marea_mass_adjusted": aero_mass_adj,
        "ca_aspectratio_allometry_adjusted": aero_allom,
        "ca_oe_checked_uninfected": int((ca["Oe.check"] == 0).sum()),
        "ca_oe_checked_infected": int((ca["Oe.check"] == 1).sum()),
        "_bb_df": bb,
        "_ca_df": ca,
    }


def run_pillar3_demography():
    rng = np.random.default_rng(SEED + 2)

    # 1. Xerces Western Monarch Count 1997-2025 site-level matrix
    wb = openpyxl.load_workbook(DATA_DIR / "wmc_2025.xlsx", data_only=True)
    ws = wb["Site Counts by County"]
    rows_w = list(ws.iter_rows(values_only=True))
    hdr_w = list(rows_w[0])
    yr_cols = [(int(str(h).strip()), j) for j, h in enumerate(hdr_w) if str(h).strip().isdigit() and 1997 <= int(str(h).strip()) <= 2025]
    w_yrs = np.array([y for y, _ in yr_cols])

    mat, counties = [], []
    for r in rows_w[1:]:
        if (r[0] is None and r[1] is None) or (isinstance(r[0], str) and "total" in r[0].lower()) or (isinstance(r[1], str) and "total" in r[1].lower()):
            continue
        vals = []
        for _, j in yr_cols:
            v = r[j]
            try:
                vals.append(float(v)) if v is not None and str(v).strip() not in ("", "-", "NA", "N/A", "ND") else vals.append(np.nan)
            except Exception:
                vals.append(np.nan)
        mat.append(vals)
        counties.append(str(r[2]))
    M = np.array(mat, dtype=float)
    obs_per_site = np.sum(~np.isnan(M), axis=1)
    core25_mask = obs_per_site >= 25
    sub5_mask = obs_per_site >= 5

    # Exact Two-Way Site + Year Fixed Effects on log1p(count) for all sites monitored >= 5 years
    M5 = M[sub5_mask]
    a_s, b_t = np.zeros(M5.shape[0]), np.zeros(M5.shape[1])
    for _ in range(400):
        for s in range(M5.shape[0]):
            m = ~np.isnan(M5[s])
            a_s[s] = np.mean(np.log1p(M5[s, m]) - b_t[m])
        for t in range(M5.shape[1]):
            m = ~np.isnan(M5[:, t])
            b_t[t] = np.mean(np.log1p(M5[m, t]) - a_s[m])
        b_t -= b_t[0]

    w_raw = np.nansum(M, axis=0)
    w_sites = np.sum(~np.isnan(M), axis=0)
    w_mean = w_raw / w_sites
    w_core25 = np.nansum(M[core25_mask], axis=0)
    w_top5 = np.array([
        float(np.sum(np.sort(M[~np.isnan(M[:, j]), j])[-5:]) / w_raw[j]) if w_raw[j] > 0 else np.nan
        for j in range(len(w_yrs))
    ])

    trends = {}
    for name, ser in [
        ("raw_total", np.log(w_raw)),
        ("mean_per_site", np.log(w_mean)),
        ("core25_sum", np.log(w_core25)),
        ("two_way_fe", b_t),
    ]:
        sl, ic, r, p, se = stats.linregress(w_yrs, ser)
        trends[name] = {
            "slope_log_yr": float(sl),
            "pct_per_yr": float((np.exp(sl) - 1.0) * 100.0),
            "r": float(r),
            "p": float(p),
        }

    # Within-winter survival (2016-2025) from Graphs sheet
    ws_g = wb["Graphs"]
    ms_off, ls_off = {}, {}
    mode = None
    for r in ws_g.iter_rows(values_only=True):
        vals = [x for x in r if x is not None]
        if not vals:
            continue
        s0 = str(vals[0])
        if "Mid-Season" in s0:
            mode = "MS"
            continue
        if "Late-Season" in s0:
            mode = "LS"
            continue
        if "Early-Season" in s0:
            mode = "ES"
            continue
        if mode == "MS" and isinstance(vals[0], (int, float)):
            ms_off[int(vals[0])] = (float(vals[1]), int(vals[2]))
        elif mode == "LS" and "-" in s0 and s0[:4].isdigit():
            ls_off[int(s0[:4])] = (float(vals[1]), int(vals[2]))

    # 2. Eastern WWF-Mexico 1994-2025
    ea_hist = pd.read_csv(DATA_DIR / "Monarchs_winter_1994-2018.csv")[["yr", "dec"]]
    ea_ext = pd.DataFrame({"yr": list(WWF_2019_2025.keys()), "dec": list(WWF_2019_2025.values())})
    ea = pd.concat([ea_hist, ea_ext], ignore_index=True).sort_values("yr").reset_index(drop=True)
    sl_e, _, r_e, p_e, _ = stats.linregress(ea["yr"], np.log(ea["dec"]))
    trends["east_wwf_1994_2025"] = {
        "slope_log_yr": float(sl_e),
        "pct_per_yr": float((np.exp(sl_e) - 1.0) * 100.0),
        "r": float(r_e),
        "p": float(p_e),
    }

    # 3. Trans-continental synchrony (1997-2025, 29 winters, 28 growth transitions + 1,000 permutations)
    w_df = pd.DataFrame({
        "yr": w_yrs,
        "w_sites": w_sites,
        "w_raw": w_raw,
        "w_mean_site": w_mean,
        "w_core25": w_core25,
        "w_fe_log": b_t,
        "w_top5_share": w_top5,
    })
    m_df = pd.merge(ea, w_df, on="yr", how="left")
    ov = m_df.dropna(subset=["w_raw"]).copy()

    sync = {}
    for key, wser in [
        ("raw", np.log(ov["w_raw"].values)),
        ("core25", np.log(ov["w_core25"].values)),
        ("two_way_fe", ov["w_fe_log"].values),
    ]:
        eser = np.log(ov["dec"].values)
        r_lvl, p_lvl = stats.pearsonr(eser, wser)
        rho_lvl, prho_lvl = stats.spearmanr(eser, wser)
        # Detrended levels
        t_idx = ov["yr"].values - ov["yr"].values.mean()
        e_det = eser - np.polyval(np.polyfit(t_idx, eser, 1), t_idx)
        w_det = wser - np.polyval(np.polyfit(t_idx, wser, 1), t_idx)
        r_det, p_det = stats.pearsonr(e_det, w_det)
        # Annual growth rates r_t
        re_g = np.diff(eser)
        rw_g = np.diff(wser)
        r_gr, p_gr = stats.pearsonr(re_g, rw_g)
        rho_gr, prho_gr = stats.spearmanr(re_g, rw_g)
        perm_r = np.array([stats.pearsonr(re_g, rng.permutation(rw_g))[0] for _ in range(1000)])
        p_perm = float((np.sum(np.abs(perm_r) >= abs(r_gr)) + 1) / 1001.0)
        sync[key] = {
            "level_r": float(r_lvl), "level_p": float(p_lvl),
            "level_rho": float(rho_lvl), "level_rho_p": float(prho_lvl),
            "detrended_level_r": float(r_det), "detrended_level_p": float(p_det),
            "growth_r": float(r_gr), "growth_p": float(p_gr),
            "growth_rho": float(rho_gr), "growth_rho_p": float(prho_gr),
            "growth_perm_p": p_perm,
        }

    # 4. NASA POWER MERRA-2 seasonal climate features (1994-2025)
    nasa = json.loads((DATA_DIR / "nasa_power_1994_2025.json").read_text(encoding="utf-8"))
    c_rows = []
    for yr in range(1994, 2026):
        rec = {"yr": yr}
        for sname, par in nasa.items():
            keys = [k for k in par["T2M"].keys() if k.startswith(str(yr))]
            mos = np.array([int(k[4:6]) for k in keys])
            def g(p):
                v = np.array([par[p][k] for k in keys], dtype=float)
                v[v <= -900] = np.nan
                return v
            tm, tx, pr, ws, wd = g("T2M"), g("T2M_MAX"), g("PRECTOTCORR"), g("WS50M"), g("WD50M")
            vn = -ws * np.cos(np.radians(wd))  # >0 = southerly (northward)
            for tag, mlist in [("wint", [1, 2]), ("spr", [3, 4]), ("sum", [6, 7, 8]), ("fall", [9, 10]), ("late_sum", [8, 9, 10])]:
                sel = np.isin(mos, mlist)
                rec[f"{sname}_{tag}_T"] = float(np.nanmean(tm[sel]))
                rec[f"{sname}_{tag}_hot32"] = float(np.nansum(tx[sel] >= 32.0))
                rec[f"{sname}_{tag}_hot35"] = float(np.nansum(tx[sel] >= 35.0))
                rec[f"{sname}_{tag}_P"] = float(np.nansum(pr[sel]))
                rec[f"{sname}_{tag}_Vn"] = float(np.nanmean(vn[sel]))
        c_rows.append(rec)
    clim = pd.DataFrame(c_rows)
    clim["E_TX_spr_T"]     = clim[["E_TX_Austin_spr_T", "E_TX_Dallas_spr_T"]].mean(axis=1)
    clim["E_TX_spr_P"]     = clim[["E_TX_Austin_spr_P", "E_TX_Dallas_spr_P"]].mean(axis=1)
    clim["E_TX_spr_Vn50"]  = clim[["E_TX_Austin_spr_Vn", "E_TX_Dallas_spr_Vn"]].mean(axis=1)
    clim["E_MW_sum_T"]     = clim[["E_IA_DesMoines_sum_T", "E_IN_Indianapolis_sum_T", "E_WI_Madison_sum_T"]].mean(axis=1)
    clim["E_MW_sum_hot32"] = clim[["E_IA_DesMoines_sum_hot32", "E_IN_Indianapolis_sum_hot32", "E_WI_Madison_sum_hot32"]].mean(axis=1)
    clim["E_MW_sum_P"]     = clim[["E_IA_DesMoines_sum_P", "E_IN_Indianapolis_sum_P", "E_WI_Madison_sum_P"]].mean(axis=1)
    clim["E_GP_fall_T"]    = clim[["E_OK_Tulsa_fall_T", "E_TX_Dallas_fall_T"]].mean(axis=1)
    clim["E_GP_fall_P"]    = clim[["E_OK_Tulsa_fall_P", "E_TX_Dallas_fall_P"]].mean(axis=1)
    clim["E_GP_fall_Vn50"] = clim[["E_OK_Tulsa_fall_Vn", "E_TX_Dallas_fall_Vn"]].mean(axis=1)

    clim["W_CA_wint_P"]    = clim[["W_CA_Sacramento_wint_P", "W_CA_Monterey_wint_P", "W_CA_SantaBarbara_wint_P"]].mean(axis=1)
    clim["W_CA_spr_T"]     = clim[["W_CA_Sacramento_spr_T", "W_CA_Fresno_spr_T"]].mean(axis=1)
    clim["W_CA_spr_P"]     = clim[["W_CA_Sacramento_spr_P", "W_CA_Fresno_spr_P"]].mean(axis=1)
    clim["W_GB_sum_T"]     = clim[["W_ID_Boise_sum_T", "W_NV_Reno_sum_T"]].mean(axis=1)
    clim["W_GB_sum_hot35"] = clim[["W_ID_Boise_sum_hot35", "W_NV_Reno_sum_hot35"]].mean(axis=1)
    clim["W_GB_sum_P"]     = clim[["W_ID_Boise_sum_P", "W_NV_Reno_sum_P"]].mean(axis=1)
    clim["W_CA_fall_T"]    = clim[["W_CA_Sacramento_fall_T", "W_CA_Monterey_fall_T"]].mean(axis=1)
    clim["W_CA_AugOct_hot35"] = clim[["W_CA_Sacramento_late_sum_hot35", "W_CA_Fresno_late_sum_hot35"]].mean(axis=1)

    full_df = pd.merge(m_df, clim, on="yr")
    full_df["east_logN"] = np.log(full_df["dec"])
    full_df["east_logN_prev"] = full_df["east_logN"].shift(1)
    full_df["east_r"] = full_df["east_logN"] - full_df["east_logN_prev"]
    full_df["west_fe_prev"] = full_df["w_fe_log"].shift(1)
    full_df["west_r_fe"] = full_df["w_fe_log"] - full_df["west_fe_prev"]
    full_df["west_c25_log"] = np.log(full_df["w_core25"])
    full_df["west_c25_prev"] = full_df["west_c25_log"].shift(1)
    full_df["west_r_c25"] = full_df["west_c25_log"] - full_df["west_c25_prev"]

    # Ricker density dependence + Random-Walk Hurwicz-bias Monte Carlo calibration (1,000 sims!)
    def ricker_attribution(df, ycol, prevcol, feats):
        sub = df.dropna(subset=[ycol, prevcol]).copy()
        f0 = ols_fit(sub[[prevcol]].values, sub[ycol].values)
        # Random-walk null for Hurwicz bias on beta_prev (same length N)
        n_tr = len(sub)
        rw_betas = np.zeros(1000)
        for i in range(1000):
            x = np.cumsum(rng.normal(size=n_tr + 1))
            dx = np.diff(x)
            xp = x[:-1]
            rw_betas[i] = float(np.cov(xp, dx, ddof=1)[0, 1] / np.var(xp, ddof=1))
        hurwicz_p = float((np.sum(rw_betas <= f0["beta"][1]) + 1) / 1001.0)

        rows_out = []
        for f in feats:
            r_bi, p_bi = stats.pearsonr(sub[f], sub[ycol])
            f1 = ols_fit(sub[[prevcol, f]].values, sub[ycol].values)
            # 1,000-permutation p for climate predictor (Freedman-Lane)
            X_red = np.column_stack([np.ones(n_tr), sub[prevcol].values])
            b_red, _, _, _ = np.linalg.lstsq(X_red, sub[ycol].values, rcond=None)
            yhat_red = X_red @ b_red
            e_red = sub[ycol].values - yhat_red
            X_full = np.column_stack([np.ones(n_tr), sub[[prevcol, f]].values])
            XtX_inv = np.linalg.inv(X_full.T @ X_full)
            t_p = np.zeros(1000)
            for pi in range(1000):
                yp = yhat_red + rng.permutation(e_red)
                bp = XtX_inv @ (X_full.T @ yp)
                rp = yp - X_full @ bp
                s2p = np.sum(rp ** 2) / (n_tr - 3)
                t_p[pi] = bp[2] / np.sqrt(s2p * XtX_inv[2, 2])
            p_perm = float((np.sum(np.abs(t_p) >= abs(f1["t"][2])) + 1) / 1001.0)

            # Future lead-year (t+1) negative control
            f_lead = df[f].shift(-1).loc[sub.index]
            ml = f_lead.notna()
            f_nc = ols_fit(np.column_stack([sub.loc[ml, prevcol].values, f_lead[ml].values]), sub.loc[ml, ycol].values)
            rows_out.append({
                "feature": f,
                "biv_r": float(r_bi),
                "biv_p": float(p_bi),
                "partial_beta": float(f1["beta"][2]),
                "partial_t": float(f1["t"][2]),
                "partial_p": float(f1["p"][2]),
                "partial_perm_p": p_perm,
                "r2": f1["r2"],
                "loyo_r2": f1["loyo_r2"],
                "delta_loyo_r2": float(f1["loyo_r2"] - f0["loyo_r2"]),
                "lead_t1_p": float(f_nc["p"][2]),
                "lead_t1_loyo_r2": f_nc["loyo_r2"],
            })
        return {
            "n_transitions": int(n_tr),
            "ricker_only": {
                "beta_prev": float(f0["beta"][1]),
                "t_prev": float(f0["t"][1]),
                "p_ols": float(f0["p"][1]),
                "rw_hurwicz_null_mean": float(rw_betas.mean()),
                "rw_hurwicz_p": hurwicz_p,
                "r2": f0["r2"],
                "loyo_r2": f0["loyo_r2"],
            },
            "climate_models": rows_out,
        }

    east_attr = ricker_attribution(
        full_df, "east_r", "east_logN_prev",
        ["E_TX_spr_T", "E_TX_spr_P", "E_TX_spr_Vn50", "E_MW_sum_T", "E_MW_sum_hot32", "E_MW_sum_P", "E_GP_fall_T", "E_GP_fall_P", "E_GP_fall_Vn50"],
    )
    west_attr = ricker_attribution(
        full_df, "west_r_fe", "west_fe_prev",
        ["W_CA_wint_P", "W_CA_spr_T", "W_CA_spr_P", "W_GB_sum_T", "W_GB_sum_hot35", "W_GB_sum_P", "W_CA_fall_T", "W_CA_AugOct_hot35"],
    )

    # Within-winter survival summary (2016-2025)
    surv_rows = []
    for yr in sorted(ls_off.keys()):
        ms_tot, ms_s = ms_off[yr]
        ls_tot, ls_s = ls_off[yr]
        p_dj = []
        for st in ["W_CA_Monterey", "W_CA_SantaBarbara"]:
            par = nasa[st]["PRECTOTCORR"]
            p_dj.append(sum(v for k, v in par.items() if v > -900 and (k.startswith(f"{yr}12") or k.startswith(f"{yr+1}01"))))
        surv_rows.append({
            "winter": f"{yr}-{yr+1}",
            "ms_total": ms_tot, "ms_sites": ms_s,
            "ls_total": ls_tot, "ls_sites": ls_s,
            "ls_ms_raw": float(ls_tot / ms_tot),
            "ls_ms_persite": float((ls_tot / ls_s) / (ms_tot / ms_s)),
            "dec_jan_coastal_rain_mm": float(np.mean(p_dj)),
        })
    sdf = pd.DataFrame(surv_rows)
    r_sv, p_sv = stats.pearsonr(sdf["ls_ms_persite"], sdf["dec_jan_coastal_rain_mm"])

    # Rebound & crash ratios + spatial concentration
    i20, i21, i23, i24 = [int(np.where(w_yrs == y)[0][0]) for y in (2020, 2021, 2023, 2024)]
    r_conc, p_conc = stats.pearsonr(w_top5, np.log(w_raw))

    return {
        "n_western_sites_total": int(M.shape[0]),
        "n_western_core25_sites": int(core25_mask.sum()),
        "n_western_fe_sites_ge5yr": int(sub5_mask.sum()),
        "sites_monitored_1997_vs_2021_vs_2025": [int(w_sites[0]), int(w_sites[i21]), int(w_sites[-1])],
        "trends": trends,
        "rebound_2020_2021": {
            "raw_ratio": float(w_raw[i21] / w_raw[i20]),
            "core25_ratio": float(w_core25[i21] / w_core25[i20]),
            "fe_exp_ratio": float(np.exp(b_t[i21] - b_t[i20])),
        },
        "crash_2023_2024": {
            "raw_pct_change": float((w_raw[i24] / w_raw[i23] - 1.0) * 100.0),
            "core25_pct_change": float((w_core25[i24] / w_core25[i23] - 1.0) * 100.0),
            "fe_exp_pct_change": float((np.exp(b_t[i24] - b_t[i23]) - 1.0) * 100.0),
        },
        "spatial_concentration_top5_vs_logN": {"r": float(r_conc), "p": float(p_conc)},
        "transcontinental_synchrony": sync,
        "east_climate_attribution": east_attr,
        "west_climate_attribution": west_attr,
        "western_within_winter_survival": surv_rows,
        "within_winter_rain_corr": {"r": float(r_sv), "p": float(p_sv)},
        "_full_df": full_df,
    }


def make_figures(p1, p2, p3):
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
    })

    # === FIGURE 1: Global PCA, Faster-Z Founder Drift, & Serial Founder Decay ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: PCA on 8 high-CR global populations (6,490 shared SNPs)
    ax = axes[0]
    pca_df = p1["_pca_df"]
    palette = {
        "ENA": "#d62728", "WNA": "#ff7f0e", "HAW": "#2ca02c",
        "QLD": "#1f77b4", "NSW": "#17becf", "GUA": "#9467bd",
        "ROT": "#8c564b", "SAI": "#e377c2",
    }
    markers = {"ENA": "o", "WNA": "^", "HAW": "s", "QLD": "D", "NSW": "v", "GUA": "P", "ROT": "X", "SAI": "*"}
    for pop in ["ENA", "WNA", "HAW", "QLD", "NSW", "GUA", "ROT", "SAI"]:
        sub = pca_df[pca_df["pop"] == pop]
        ax.scatter(sub["PC1"], sub["PC2"], c=palette[pop], marker=markers[pop], s=32, alpha=0.82, edgecolors="white", linewidths=0.3, label=f"{pop} (n={len(sub)})")
    ve = p1["pca_var_exp"]
    ax.set_xlabel(f"PC1 ({ve[0]*100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({ve[1]*100:.1f}% variance)")
    ax.set_title("A. Global PCA (6,490 Shared SNPs)\nENA & WNA Overlap Completely (WC Fst = +0.0004)")
    ax.legend(fontsize=7.2, ncol=2, frameon=True, loc="best")
    ax.grid(alpha=0.2)

    # Panel B: Faster-Z vs Autosome Fst across 3 Pacific clades + ENA vs WNA Negative Control
    ax = axes[1]
    fz = p1["_faster_z_df"]
    x = np.arange(len(fz))
    w = 0.35
    b1 = ax.bar(x - w / 2, fz["fst_auto"], width=w, color="#4c78a8", label="Autosomal (10,778 SNPs)")
    b2 = ax.bar(x + w / 2, fz["fst_Z"], width=w, color="#e45756", label="Z-Linked (606 SNPs, 9 scaffolds)")
    labels_b = ["ENA vs WNA\n(Neg. Ctrl)", "NAM vs\nHAW", "NAM vs\nMAR", "NAM vs\nAUS", "NAM vs\nALL PAC"]
    ax.set_xticks(x)
    ax.set_xticklabels(labels_b, fontsize=8.2)
    ax.set_ylabel("Weir-Cockerham Fst")
    ax.set_title("B. Faster-Z Island Founder Drift (1.11x-1.32x)\nNeutral 3/4 Ne Explains Z-Linked Clock Peaks")
    for i, r in fz.iterrows():
        ytop = max(r["fst_auto"], r["fst_Z"]) + 0.008
        if i == 0:
            txt = f"p={r['mw_p']:.2f}\n(null)"
        else:
            txt = f"{r['ratio_Z_to_auto']:.2f}x\np={r['mw_p']:.1e}"
        ax.text(i, ytop, txt, ha="center", va="bottom", fontsize=7.2, fontweight="bold" if i > 0 else "normal")
    ax.set_ylim(-0.01, 0.355)
    ax.axhline(0, color="black", lw=0.7)
    ax.legend(fontsize=7.5, loc="upper left", frameon=True)
    ax.grid(axis="y", alpha=0.2)

    # Panel C: Rarefied (n=4 diploids) Polymorphic Fraction vs Distance from WNA
    ax = axes[2]
    pdiv = p1["_pop_div_df"]
    for _, r in pdiv.iterrows():
        ax.errorbar(r["dist_from_WNA_km"] / 1000.0, r["rarefied_poly_mean"], yerr=r["rarefied_poly_sd"],
                    fmt="o", color=palette[r["pop"]], markersize=7, capsize=3, elinewidth=1.2)
        offsets = {
            "WNA": (0.25, 0.005), "ENA": (0.25, 0.005), "HAW": (0.25, 0.005),
            "ROT": (0.25, 0.005), "GUA": (0.30, 0.003), "SAI": (-1.15, -0.014),
            "QLD": (0.25, -0.006), "NSW": (0.25, 0.005),
        }
        dx, dy = offsets.get(r["pop"], (0.25, 0.005))
        ax.text(r["dist_from_WNA_km"] / 1000.0 + dx, r["rarefied_poly_mean"] + dy, r["pop"], fontsize=8, fontweight="bold", color=palette[r["pop"]])
    xs = np.linspace(0, 12.5, 100)
    sl, ic = np.polyfit(pdiv["dist_from_WNA_km"] / 1000.0, pdiv["rarefied_poly_mean"], 1)
    ax.plot(xs, sl * xs + ic, "--", color="#333333", lw=1.2)
    fc = p1["founder_poly_corr"]
    ax.text(0.05, 0.08, f"r = {fc['r']:.3f}, p = {fc['p']:.4f}\n(Rarefied n=4 diploids, 100 reps)", transform=ax.transAxes,
            fontsize=8, bbox=dict(boxstyle="round,pad=0.3", fc="#f7f7f7", ec="#cccccc"))
    ax.set_xlabel("Great-Circle Distance from WNA (1,000 km)")
    ax.set_ylabel("Rarefied Polymorphic Fraction (n=4)")
    ax.set_title("C. Out-of-North-America Serial Founder Decay\n(Sample-Size-Controlled Diversity Gradient)")
    ax.set_xlim(-0.6, 13.5)
    ax.set_ylim(0.10, 0.30)
    ax.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig1_genomics_panmixia_and_faster_z.png", dpi=150)
    plt.close(fig)

    # === FIGURE 2: BayesB Ecological Fallacy, Zero-Leakage GBLUP, & CA Wing Aerodynamics Paradox ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    # Panel A: BayesB_leave_one_out_cv.txt forensics
    ax = axes[0]
    bb = p2["_bb_df"]
    m200 = bb["obs"] == 200.0
    m1000 = bb["obs"] == 1000.0
    mmx = ~(m200 | m1000)
    ax.scatter(bb.loc[m200, "obs"] + np.random.default_rng(1).normal(0, 35, m200.sum()), bb.loc[m200, "pred"],
               c="#2ca02c", s=34, alpha=0.8, label="Dummy 200 km (n=20)")
    ax.scatter(bb.loc[m1000, "obs"] + np.random.default_rng(2).normal(0, 35, m1000.sum()), bb.loc[m1000, "pred"],
               c="#ff7f0e", s=34, alpha=0.8, label="Dummy 1,000 km (n=20)")
    ax.scatter(bb.loc[mmx, "obs"], bb.loc[mmx, "pred"], c="#d62728", s=34, alpha=0.8, label="Mexico cont. (n=50)")
    # Trend lines: pooled vs within Mexico
    x_all = np.linspace(150, 4050, 100)
    sl_a, ic_a = np.polyfit(bb["obs"], bb["pred"], 1)
    ax.plot(x_all, sl_a * x_all + ic_a, "--", color="black", lw=1.2, label=f"Pooled r={p2['bayesb_forensics']['pooled_r']:+.2f}")
    x_m = np.linspace(1500, 4050, 100)
    sl_m, ic_m = np.polyfit(bb.loc[mmx, "obs"], bb.loc[mmx, "pred"], 1)
    ax.plot(x_m, sl_m * x_m + ic_m, "-", color="#d62728", lw=1.8, label=f"Mexico-only r={p2['bayesb_forensics']['within_mexico_r']:+.2f} (NS)")
    ax.set_xlabel("Observed / Assigned Distance (km)")
    ax.set_ylabel("BayesB Predicted Distance (km)")
    ax.set_title("A. Genomic Prediction Ecological Fallacy\n(Within-Mexico Accuracy Collapses to Zero)")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(alpha=0.2)

    # Panel B: California 182 monarchs - Wing Area vs delD (Strong Isometric Size Selection)
    ax = axes[1]
    ca = p2["_ca_df"].dropna(subset=["delD", "MArea", "sex"])
    for sx, col, mk in [("M", "#1f77b4", "o"), ("F", "#e377c2", "^")]:
        sub = ca[ca["sex"] == sx]
        ax.scatter(sub["delD"], sub["MArea"], c=col, marker=mk, s=26, alpha=0.72, label=f"Sex={sx} (n={len(sub)})")
    xs = np.linspace(ca["delD"].min(), ca["delD"].max(), 100)
    sl, ic = np.polyfit(ca["delD"], ca["MArea"], 1)
    ax.plot(xs, sl * xs + ic, "-", color="#111111", lw=1.8)
    a_area = [x for x in p2["ca_aerodynamics"] if x["trait"] == "MArea"][0]
    a_mass = p2["ca_marea_mass_adjusted"]
    ax.text(0.04, 0.05,
            f"OLS (+sex,site,yr): t = {a_area['t_delD']:.2f}, p = {a_area['p_delD']:.2e}\n"
            f"Mass-adjusted (n={a_mass['n']}): t = {a_mass['t_delD']:.2f}, p = {a_mass['p_delD']:.2e}",
            transform=ax.transAxes, fontsize=7.6, bbox=dict(boxstyle="round,pad=0.3", fc="#f7f7f7", ec="#cccccc"))
    ax.set_xlabel("Wing δ²H / δD (‰; more negative = farther North)")
    ax.set_ylabel("Mean Forewing Area (cm²)")
    ax.set_title("B. California Wing Area vs. Natal Origin (n=182)\nLonger Migrants Have Larger Wings / Lower Wing Loading")
    ax.legend(fontsize=7.8, loc="upper right")
    ax.grid(alpha=0.2)

    # Panel C: Wing Size vs Shape Partial t-statistics (Controlled for Sex, Site, Year)
    ax = axes[2]
    aero = p2["ca_aerodynamics"]
    traits = ["Wing Area\n(MArea)", "Wing Length\n(MLength)", "Wing Width\n(MWidth)", "Aspect Ratio\n(L/W)", "Roundness"]
    tvals = [-x["t_delD"] for x in aero]  # Flip sign so >0 = HIGHER trait value in LONGER (more negative delD) migrants!
    cols_c = ["#d62728" if x["p_delD"] < 0.01 else "#888888" for x in aero]
    y_pos = np.arange(len(traits))
    ax.barh(y_pos, tvals, color=cols_c, height=0.58)
    ax.axvline(0, color="black", lw=0.8)
    ax.axvline(1.97, color="#444444", ls="--", lw=0.9, label="p = 0.05 (|t|=1.97)")
    ax.axvline(-1.97, color="#444444", ls="--", lw=0.9)
    for i, (tv, x) in enumerate(zip(tvals, aero)):
        ha = "left" if tv >= 0 else "right"
        dx = 0.12 if tv >= 0 else -0.12
        ptxt = f"p={x['p_delD']:.1e}" if x["p_delD"] < 0.001 else f"p={x['p_delD']:.2f}"
        ax.text(tv + dx, i, ptxt, va="center", ha=ha, fontsize=7.8, fontweight="bold" if x["p_delD"] < 0.01 else "normal")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(traits, fontsize=8.5)
    ax.set_xlabel("Partial t-stat (+ = Larger in Longer-Distance Migrants)")
    ax.set_title("C. Isometric Size vs. Shape Paradox (n=182)\nSize Strongly Selected; Aspect Ratio Strictly Null")
    ax.set_xlim(-2.5, 6.4)
    ax.legend(fontsize=7.5, loc="lower right")
    ax.grid(axis="x", alpha=0.2)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_gblup_audit_and_wing_aerodynamics.png", dpi=150)
    plt.close(fig)

    # === FIGURE 3: 29-32 Yr Continental Demography, Effort Masking, Synchrony & MERRA-2 Climate ===
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))
    fdf = p3["_full_df"]
    ov = fdf.dropna(subset=["w_raw"]).copy()

    # Panel A: Western Effort Masking & Real Boom-Bust (Raw vs Core>=25 vs Two-Way FE, indexed to 1997=1.0)
    ax = axes[0]
    yrs = ov["yr"].values
    ax.semilogy(yrs, ov["w_raw"] / ov["w_raw"].iloc[0], "o-", color="#999999", lw=1.4, ms=3.5,
                label=f"Raw Total ({p3['trends']['raw_total']['pct_per_yr']:+.1f}%/yr)")
    ax.semilogy(yrs, ov["w_core25"] / ov["w_core25"].iloc[0], "s-", color="#1f77b4", lw=1.7, ms=3.8,
                label=f"Core ≥25yr Groves ({p3['trends']['core25_sum']['pct_per_yr']:+.1f}%/yr)")
    ax.semilogy(yrs, np.exp(ov["w_fe_log"]), "^-", color="#d62728", lw=1.7, ms=3.8,
                label=f"Site+Year FE ({p3['trends']['two_way_fe']['pct_per_yr']:+.1f}%/yr)")
    ax2 = ax.twinx()
    ax2.bar(yrs, ov["w_sites"], color="#cccccc", alpha=0.30, width=0.75, label="Sites Monitored")
    ax2.set_ylabel("Sites Monitored (bars)", color="#666666", fontsize=8.5)
    ax2.tick_params(axis="y", colors="#666666", labelsize=8)
    ax2.set_ylim(0, 650)
    ax.set_xlabel("Overwintering Year")
    ax.set_ylabel("Relative Abundance (1997 = 1.0, log)")
    ax.set_title("A. Western Effort Masking & Real Boom-Bust\n(2.8x Site Expansion Masks Steeper True Decline)")
    ax.legend(fontsize=7.3, loc="lower left")
    ax.grid(alpha=0.2)

    # Panel B: Trans-Continental Growth-Rate Decoupling (East r_t vs West FE r_t, 1998-2025)
    ax = axes[1]
    tr = ov.dropna(subset=["east_r", "west_r_fe"]).copy()
    ax.scatter(tr["east_r"], tr["west_r_fe"], c="#2b5c8f", s=38, alpha=0.82, edgecolors="white", linewidths=0.4)
    for yr_lab in [2018, 2020, 2021, 2023, 2024]:
        row = tr[tr["yr"] == yr_lab]
        if len(row):
            ax.annotate(str(yr_lab), (row["east_r"].iloc[0], row["west_r_fe"].iloc[0]),
                        textcoords="offset points", xytext=(5, 4), fontsize=7.5, color="#333333")
    ax.axhline(0, color="#888888", ls=":", lw=0.8)
    ax.axvline(0, color="#888888", ls=":", lw=0.8)
    sy = p3["transcontinental_synchrony"]["two_way_fe"]
    sy_r = p3["transcontinental_synchrony"]["raw"]
    ax.text(0.04, 0.05,
            f"Two-Way FE: r = {sy['growth_r']:+.3f} (p = {sy['growth_p']:.3f})\n"
            f"Raw Total:  r = {sy_r['growth_r']:+.3f} (p = {sy_r['growth_p']:.3f})\n"
            f"1,000-perm p = {sy['growth_perm_p']:.3f}",
            transform=ax.transAxes, fontsize=7.8, bbox=dict(boxstyle="round,pad=0.3", fc="#f7f7f7", ec="#cccccc"))
    ax.set_xlabel("Eastern Annual Log-Growth r_t (WWF-Mexico)")
    ax.set_ylabel("Western Annual Log-Growth r_t (Site+Year FE)")
    ax.set_title("B. Trans-Continental Demographic Decoupling\n(Genetically One Pool; Demographically Independent)")
    ax.grid(alpha=0.2)

    # Panel C: NASA POWER MERRA-2 Climate Attribution LOYO CV R2 + Lead-Year (t+1) Negative Controls
    ax = axes[2]
    ea_attr = p3["east_climate_attribution"]
    we_attr = p3["west_climate_attribution"]
    e_base = ea_attr["ricker_only"]["loyo_r2"]
    w_base = we_attr["ricker_only"]["loyo_r2"]
    e_mwp = [x for x in ea_attr["climate_models"] if x["feature"] == "E_MW_sum_P"][0]
    e_txv = [x for x in ea_attr["climate_models"] if x["feature"] == "E_TX_spr_Vn50"][0]
    e_txt = [x for x in ea_attr["climate_models"] if x["feature"] == "E_TX_spr_T"][0]
    w_sprp = [x for x in we_attr["climate_models"] if x["feature"] == "W_CA_spr_P"][0]
    w_gbh = [x for x in we_attr["climate_models"] if x["feature"] == "W_GB_sum_hot35"][0]

    items = [
        ("East:\nDensity\nOnly", e_base, "#777777"),
        ("East:\n+Midwest\nSum. Rain", e_mwp["loyo_r2"], "#2ca02c"),
        ("East:\n+MW Rain\nLead(t+1)", e_mwp["lead_t1_loyo_r2"], "#bcbd22"),
        ("East:\n+TX Spr.\n50m Wind", e_txv["loyo_r2"], "#1f77b4"),
        ("West:\nDensity\nOnly", w_base, "#777777"),
        ("West:\n+CA Spr.\nRain", w_sprp["loyo_r2"], "#ff7f0e"),
        ("West:\n+GB Heat\n≥35°C", w_gbh["loyo_r2"], "#d62728"),
    ]
    xp = np.arange(len(items))
    vals = [x[1] for x in items]
    cols = [x[2] for x in items]
    ax.bar(xp, vals, color=cols, width=0.58)
    ax.axhline(0, color="black", lw=0.8)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.007 if v >= 0 else v - 0.016, f"{v:+.3f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=7.5, fontweight="bold")
    ax.set_xticks(xp)
    ax.set_xticklabels([x[0] for x in items], fontsize=7.3)
    ax.set_ylabel("Out-of-Sample LOYO CV R²")
    ax.set_title("C. MERRA-2 Climate Attribution (LOYO CV)\nMidwest Rain Doubles East Skill; West Null")
    ax.set_ylim(-0.02, 0.275)
    ax.grid(axis="y", alpha=0.2)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_continental_demography_and_climate.png", dpi=150)
    plt.close(fig)


def main():
    print("[1/5] Downloading / verifying public datasets...")
    manifest = download_all()

    print("[2/5] Loading 11,384 SNPs x 287 global monarchs...")
    G, scfs, poss, inds, pops = load_genotypes()

    print("[3/5] Running Pillar 1: Global Genomics, Faster-Z & Forensics...")
    p1 = run_pillar1_genomics(G, scfs, poss, inds, pops)

    print("[4/5] Running Pillar 2: BayesB Forensics, Zero-Leakage GBLUP & CA Wing Aerodynamics...")
    p2 = run_pillar2_phenotypes(G, scfs, poss, inds)

    print("[5/5] Running Pillar 3: 29-32 Year Continental Demography & NASA MERRA-2 Climate...")
    p3 = run_pillar3_demography()

    print("Generating figures and summary tables...")
    make_figures(p1, p2, p3)

    # Save derived summary CSVs (no copyrighted raw tables redistributed!)
    p1["_pop_div_df"].to_csv(OUT_DIR / "genomics_rarefied_diversity.csv", index=False)
    p1["_faster_z_df"].to_csv(OUT_DIR / "genomics_faster_z_summary.csv", index=False)
    demo_cols = [
        "yr", "dec", "w_sites", "w_raw", "w_mean_site", "w_core25", "w_fe_log", "w_top5_share",
        "east_r", "west_r_fe", "E_TX_spr_T", "E_TX_spr_Vn50", "E_MW_sum_P", "E_MW_sum_T",
        "W_CA_wint_P", "W_CA_spr_P", "W_GB_sum_hot35", "W_CA_AugOct_hot35",
    ]
    p3["_full_df"][demo_cols].to_csv(OUT_DIR / "demography_east_west_1994_2025.csv", index=False)

    # Clean JSON summary
    summary = {
        "sources_manifest": manifest,
        "pillar1_genomics": {k: v for k, v in p1.items() if not k.startswith("_")},
        "pillar2_phenotypes": {k: v for k, v in p2.items() if not k.startswith("_")},
        "pillar3_demography": {k: v for k, v in p3.items() if not k.startswith("_")},
    }
    (OUT_DIR / "results_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    # Print concise audit summary
    print("\n=== DONE! KEY VERIFIED METRICS ===")
    e1 = p1["ena_wna_forensics"]
    print(f"P1 ENA-WNA: Hudson={e1['hudson_all_fst']:+.5f} (perm={e1['hudson_perm_mean']:+.5f}) | Zero-missing WC Fst={e1['zero_missing_wc_fst']:+.6f} (n={e1['zero_missing_snps']}, p_perm={e1['zero_missing_perm_p']:.4f})")
    print(f"P1 Faster-Z: {p1['n_z_snps']} Z-SNPs (9 scfs), ratios={[round(x['ratio_Z_to_auto'],2) for x in p1['faster_z'][1:]]}, neg_ctrl_p={p1['faster_z'][0]['mw_p']:.4f}")
    print(f"P1 Sex discrepancies (Mexico): {p1['sex_discrepancies']}")
    print(f"P1 SW duplicates: {p1['sliding_window_forensics']['exact_duplicate_rows']}/{p1['sliding_window_forensics']['total_rows']} ({p1['sliding_window_forensics']['duplicate_pct']:.2f}%)")
    print(f"P2 BayesB: pooled r={p2['bayesb_forensics']['pooled_r']:+.4f} vs Mexico-only r={p2['bayesb_forensics']['within_mexico_r']:+.4f} (p={p2['bayesb_forensics']['within_mexico_p']:.4f})")
    for k, v in p2["gblup_5fold_50seed"].items():
        print(f"P2 GBLUP {k:15s}: n={v['n_ind']}, OOS R2={v['cv_r2_mean']:+.4f}+/-{v['cv_r2_sd']:.4f}, perm_p={v['perm_p']:.4f} | GWAS hits={p2['gwas_summary'][k]['n_bonf_hits']} (min_p={p2['gwas_summary'][k]['min_p']:.2e})")
    for r in p2["ca_aerodynamics"]:
        print(f"P2 CA Aero {r['trait']:12s}: t={r['t_delD']:+.3f}, p={r['p_delD']:.3e}, perm_p={r['p_perm_1000']:.4f}")
    print(f"P3 West Trends: raw={p3['trends']['raw_total']['pct_per_yr']:+.2f}%/yr, core25={p3['trends']['core25_sum']['pct_per_yr']:+.2f}%/yr, FE={p3['trends']['two_way_fe']['pct_per_yr']:+.2f}%/yr")
    print(f"P3 Sync (FE growth): r={p3['transcontinental_synchrony']['two_way_fe']['growth_r']:+.4f}, p={p3['transcontinental_synchrony']['two_way_fe']['growth_p']:.4f}, perm_p={p3['transcontinental_synchrony']['two_way_fe']['growth_perm_p']:.4f}")
    emw = [x for x in p3["east_climate_attribution"]["climate_models"] if x["feature"] == "E_MW_sum_P"][0]
    print(f"P3 East MW Summer Rain: biv_r={emw['biv_r']:+.3f} (p={emw['biv_p']:.4f}), partial_t={emw['partial_t']:+.2f} (p={emw['partial_p']:.4f}, perm_p={emw['partial_perm_p']:.4f}), LOYO R2={p3['east_climate_attribution']['ricker_only']['loyo_r2']:+.3f}->{emw['loyo_r2']:+.3f}, Lead(t+1) NC p={emw['lead_t1_p']:.3f}")
    print("Output files:")
    tot_b = 0
    for f in sorted(OUT_DIR.iterdir()):
        sz = f.stat().st_size
        tot_b += sz
        print(f"  {f.name:48s} {sz/1024:7.1f} KB")
    print(f"Total output size: {tot_b/1024:.1f} KB ({tot_b/1024/1024:.2f} MB)")


if __name__ == "__main__":
    main()
