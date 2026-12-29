#!/usr/bin/env python3
"""Independent verification audit of Thomson et al. (ESSD 2026) / legacy-763f2650e6f1.

Reads Copernicus XML, Zenodo R code archive (passive text only, zero execution),
Zenodo CSVs, and 4 harmonized annual ET NetCDFs via h5py. No local paths hardcoded.
"""
import argparse
import csv
import hashlib
import math
import os
import re
import zipfile
from collections import defaultdict

import h5py
import numpy as np


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def r_type7_quantile(vals, q):
    s = sorted(vals)
    n = len(s)
    h = (n - 1) * q
    lo = math.floor(h)
    hi = min(lo + 1, n - 1)
    return s[lo] + (h - lo) * (s[hi] - s[lo])


def classify_problem(q25, q75, round_fold=False):
    # Thomson et al. Eq. (1): fold = max(|Q25|, |Q75|) / min(|Q25|, |Q75|)
    # Sign agreement: same if Q25*Q75 > 0, else opposite
    same_sign = (q25 * q75) > 0
    if q25 == 0 or q75 == 0:
        fold = float("inf")
    else:
        fold = max(abs(q25), abs(q75)) / min(abs(q25), abs(q75))
    f_cmp = round(fold, 1) if round_fold else fold
    mag = f_cmp > 3.3
    direc = not same_sign
    if mag and direc:
        return "Both", fold
    if mag:
        return "Magnitude", fold
    if direc:
        return "Direction", fold
    return "None", fold


def spearman_tie_aware(a, b):
    def rank_avg(xs):
        order = sorted(range(len(xs)), key=lambda i: xs[i])
        r = [0.0] * len(xs)
        i = 0
        while i < len(xs):
            j = i
            while j + 1 < len(xs) and xs[order[j + 1]] == xs[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return np.array(r, dtype=np.float64)

    ra = rank_avg(a)
    rb = rank_avg(b)
    ra -= ra.mean()
    rb -= rb.mean()
    denom = float(np.linalg.norm(ra) * np.linalg.norm(rb))
    return 0.0 if denom == 0 else float(np.dot(ra, rb) / denom)


def rank_first(vals):
    # Rank descending (-sum_area), ties='first'
    order = sorted(range(len(vals)), key=lambda i: (-vals[i], i))
    r = [0.0] * len(vals)
    for pos, idx in enumerate(order, 1):
        r[idx] = float(pos)
    return r


def rank_avg_desc(vals):
    order = sorted(range(len(vals)), key=lambda i: -vals[i])
    r = [0.0] * len(vals)
    i = 0
    while i < len(vals):
        j = i
        while j + 1 < len(vals) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    args = ap.parse_args()
    dd = args.data_dir

    print("=== 1. R SOURCE CODE CHECK (PASSIVE) ===")
    with zipfile.ZipFile(os.path.join(dd, "code.zip")) as z:
        checks = [
            ("projects/trend_evap/figures/fig3_a_trend_consistency_prep.R", [278, 311]),
            ("projects/trend_evap/figures/fig3_b_uncertainty_ipcc.R", [89]),
            ("projects/partition_evap/01c_clean_data.R", [129]),
            ("projects/trend_evap/bootstrap/02_d_masks_mean_evap_time_series.R", [8, 9]),
            ("projects/trend_evap/bootstrap/01_f_1_topology_grid.R", [38]),
            ("projects/trend_evap/bootstrap/02_g_masks_topology.R", [29]),
            ("projects/trend_evap/bootstrap/01_g_topology_role.R", [16]),
        ]
        for rel, lnos in checks:
            full = "ithaca-ET_trend_revision-ET-code/" + rel
            lines = z.read(full).decode("utf-8", "replace").splitlines()
            for ln in lnos:
                txt = lines[ln - 1].strip() if ln <= len(lines) else "EOF"
                print(f"  {rel}:{ln}: {txt}")

    print("\n=== 2. BUG 1: ENSEMBLE INCLUSION IN ALL 44 IPCC QUARTILES ===")
    by_reg_15 = defaultdict(list)
    by_reg_14 = defaultdict(list)
    reg_macro = {}
    ens_slopes = {}
    with open(os.path.join(dd, "data_fig_IPCC_ref_regions_trends_by_product.csv"), encoding="utf-8") as f:
        for row in csv.DictReader(f):
            reg = row["IPCC_ref_region"]
            ds = row["dataset"]
            sl = float(row["slope"])
            reg_macro[reg] = row["region"]
            by_reg_15[reg].append(sl)
            if ds.lower() == "ensemble":
                ens_slopes[reg] = sl
            else:
                by_reg_14[reg].append(sl)

    agg = {}
    with open(os.path.join(dd, "data_fig_IPCC_ref_regions_problem_aggregated.csv"), encoding="utf-8") as f:
        for row in csv.DictReader(f):
            agg[row["IPCC_ref_region"]] = (
                float(row["Q25"]), float(row["Q75"]), float(row["fold"]), row["problem"], row["region"]
            )

    max_err_15 = 0.0
    max_err_14 = 0.0
    match_15 = 0
    match_14 = 0
    flips = []
    none_15, none_14 = 0, 0
    none_14_by_macro = defaultdict(int)
    round_flips = []
    for reg in sorted(agg):
        q25_csv, q75_csv, fold_csv, prob_csv, macro = agg[reg]
        q25_15, q75_15 = r_type7_quantile(by_reg_15[reg], 0.25), r_type7_quantile(by_reg_15[reg], 0.75)
        q25_14, q75_14 = r_type7_quantile(by_reg_14[reg], 0.25), r_type7_quantile(by_reg_14[reg], 0.75)
        e15 = max(abs(q25_15 - q25_csv), abs(q75_15 - q75_csv))
        e14 = max(abs(q25_14 - q25_csv), abs(q75_14 - q75_csv))
        max_err_15 = max(max_err_15, e15)
        max_err_14 = max(max_err_14, e14)
        if e15 < 1e-12:
            match_15 += 1
        if e14 < 1e-12:
            match_14 += 1
        p15_exact, f15 = classify_problem(q25_15, q75_15, False)
        p15_rnd, _ = classify_problem(q25_15, q75_15, True)
        p14_exact, f14 = classify_problem(q25_14, q75_14, False)
        if p15_exact != prob_csv:
            round_flips.append((reg, f15, p15_exact, p15_rnd, prob_csv))
        if prob_csv == "None":
            none_15 += 1
        if p14_exact == "None":
            none_14 += 1
            none_14_by_macro[macro] += 1
        if p14_exact != prob_csv:
            flips.append((reg, macro, prob_csv, p14_exact, q25_csv, q25_14, q75_csv, q75_14, f14))

    print(f"  Regions={len(agg)} match_15={match_15}/44 (max|err|={max_err_15:.2e}) match_14={match_14}/44 (max|err|={max_err_14:.2e})")
    print(f"  None count: CSV(15-member)={none_15} -> 14-member={none_14}; remaining by macro={dict(none_14_by_macro)}")
    print(f"  14-member vs CSV flips ({len(flips)}):")
    for fl in flips:
        print(f"    {fl[0]} ({fl[1]}): {fl[2]} -> {fl[3]} | Q25 {fl[4]:+.4f}->{fl[5]:+.4f} Q75 {fl[6]:+.4f}->{fl[7]:+.4f} fold={fl[8]:.3f}")
    print(f"  Exact vs CSV (rounding check at 3.3): {round_flips}")

    # Check SAU, CAU, NAU, WCA
    print("\n=== 3. KEY REGIONAL & GLOBAL CSV CHECKS ===")
    for reg in ("NAU", "CAU", "SAU", "WCA"):
        print(f"  {reg} Ensemble slope={ens_slopes.get(reg):.4f} mm yr^-2; min/max={min(by_reg_14[reg]):.3f}/{max(by_reg_14[reg]):.3f}")
    with open(os.path.join(dd, "data_fig_2_global_evap_trend.csv"), encoding="utf-8") as f:
        gl = [(r["dataset"], float(r["slope"])) for r in csv.DictReader(f)]
    slopes_gl = [s for _, s in gl]
    print(f"  Global CSV ({len(gl)} rows): min={min(slopes_gl):.4f} ({min(gl, key=lambda x:x[1])[0]}), "
          f"max={max(slopes_gl):.4f} ({max(gl, key=lambda x:x[1])[0]})")
    with open(os.path.join(dd, "data_fig_IPCC_ref_regions_problem_area_fraction.csv"), encoding="utf-8") as f:
        none_fracs = [float(r["ipcc_fraction"]) for r in csv.DictReader(f) if r["problem"] == "None"]
    print(f"  Mean 'None' area fraction across {len(none_fracs)} regions: {100*np.mean(none_fracs):.2f}%")

    print("\n=== 4. NETCDF CHECK: ETMONITOR YEAR 2000 & NEGATIVE ET_a ===")
    for fn in ("etmonitor.nc", "gldas-vic.nc", "jra55.nc", "merra2.nc"):
        with h5py.File(os.path.join(dd, fn), "r") as f:
            keys = list(f.keys())
            vname = [k for k in keys if k.lower() in ("e", "evap", "et", "var") or (f[k].ndim == 3)][0]
            arr = np.array(f[vname][:], dtype=np.float64)
            fv = f[vname].attrs.get("_FillValue", None)
            if fv is not None:
                arr = np.where(arr == float(np.ravel(fv)[0]), np.nan, arr)
            arr = np.where(np.abs(arr) > 1e10, np.nan, arr)
            neg_cnt = int(np.nansum(arr < 0))
            min_val = float(np.nanmin(arr))
            print(f"  {fn} ({vname} shape={arr.shape}): min={min_val:.2f} mm/yr, neg_cells={neg_cnt}")
            if fn == "etmonitor.nc":
                y2000 = arr[0]
                y0119 = np.nanmean(arr[1:], axis=0)
                mask = np.isfinite(y2000) & np.isfinite(y0119)
                m2000 = float(np.mean(y2000[mask]))
                m0119 = float(np.mean(y0119[mask]))
                print(f"    ETMonitor common cells={int(mask.sum())}: mean(2000)={m2000:.2f} vs mean(2001-2019)={m0119:.2f} ({100*(m2000/m0119-1):+.1f}%)")

    print("\n=== 5. TOPOLOGY RANK CSV CHECK (PRE-RANKED 1..14) ===")
    roles = ["pos_signal", "neg_signal", "signal_dampener", "opposing_majority_trend", "opposing_significance", "opposition_contributor"]
    rows_topo = list(csv.DictReader(open(os.path.join(dd, "IPCC_ref_regions_dataset_trend_topology.csv"), encoding="utf-8")))
    for rl in roles:
        vals = [int(r[rl]) for r in rows_topo]
        print(f"  {rl}: n={len(vals)} min={min(vals)} max={max(vals)} (integer ranks already computed by R)")
    print("  NOTE: raw sum_area is not in this CSV (requires 181 MB grid_dataset_trend_topology.csv, skipped).")

    # Check Fig 7 rank for GLEAM & SES
    print("\n=== 6. CHECK XML PROSE PASSAGES ===")
    xml = open(os.path.join(dd, "essd-18-8989-2026.xml"), encoding="utf-8", errors="replace").read()
    for pat in ("WSAF", "WCE", "NES", "17", "NAU", "CAU"):
        ms = list(re.finditer(r"\b" + re.escape(pat) + r"\b", xml))
        print(f"  XML '{pat}' hits={len(ms)}")


if __name__ == "__main__":
    main()
