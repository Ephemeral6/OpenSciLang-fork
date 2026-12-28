#!/usr/bin/env python3
"""Independent pure-stdlib verification of paper-check/antarctic-ice-2023-sigma.

Covers:
1. SHA-256 checksums of all 11 NSIDC v3 (Internet Archive) and v4 files.
2. Daily 5-day running mean standardized anomalies (centered/trailing,
   interpolated/raw, DOY/MMDD alignment, ddof=1/0) against NSIDC climatology
   and 16 combinations for Table 2's three self-computed baselines.
3. Monthly JJA Table 1 ranking/anomalies, July mean/missing/percent, Feb min,
   climatology min/max, 1966 rank 16, and 2x ratio (negative vs absolute).
4. Version diffs: v3 2024-05-07 (NSIDC-0081.002 NRT) vs v3 2025-06-30 & v4
   (NSIDC-0051.002 final), duplicates, missing dates, 1978-2022 identity,
   and climatology byte-for-byte identity.
"""

import csv
import datetime as dt
import hashlib
import math
import os
import re
import sys
from collections import defaultdict


def sha256_file(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def load_daily(path):
    """Return dict date -> (extent, source_str), plus duplicate count."""
    data = {}
    dups = 0
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.reader(f)
        for row in reader:
            if not row:
                continue
            try:
                y, m, d = int(row[0].strip()), int(row[1].strip()), int(row[2].strip())
                ext = float(row[3].strip())
            except (ValueError, IndexError):
                continue
            src = row[5].strip() if len(row) > 5 else ""
            date = dt.date(y, m, d)
            if date in data:
                dups += 1
            data[date] = (ext, src)
    return data, dups


def load_clim(path):
    """Return dict doy -> (mean, std)."""
    clim = {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = [p.strip() for p in line.split(",")]
            if len(parts) < 3:
                continue
            try:
                doy = int(parts[0])
                mean = float(parts[1])
                std = float(parts[2])
            except ValueError:
                continue
            clim[doy] = (mean, std)
    return clim


def load_monthly(path):
    """Return dict year -> extent."""
    out = {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = [p.strip() for p in line.split(",")]
            if len(parts) < 5:
                continue
            try:
                y = int(parts[0])
                ext = float(parts[4])
            except ValueError:
                continue
            out[y] = ext
    return out


def build_series(daily_map, start_date, end_date, interp=True):
    """Build ordered list of (date, value_or_None)."""
    if not interp:
        dates = sorted(d for d in daily_map if start_date <= d <= end_date)
        return [(d, daily_map[d][0]) for d in dates]
    # Continuous calendar with linear interpolation
    n_days = (end_date - start_date).days + 1
    dates = [start_date + dt.timedelta(days=i) for i in range(n_days)]
    vals = [daily_map[d][0] if d in daily_map else None for d in dates]
    obs_idx = [i for i, v in enumerate(vals) if v is not None]
    if not obs_idx:
        return list(zip(dates, vals))
    # Piecewise linear interpolation inside observed range
    for a, b in zip(obs_idx, obs_idx[1:]):
        if b - a > 1:
            va, vb = vals[a], vals[b]
            span = b - a
            for k in range(1, span):
                vals[a + k] = va + (vb - va) * (k / span)
    return list(zip(dates, vals))


def rolling5(series, centered=True):
    """Compute 5-point running mean over list of (date, val)."""
    out = {}
    n = len(series)
    for i in range(n):
        if centered:
            lo, hi = i - 2, i + 2
        else:
            lo, hi = i - 4, i
        if lo < 0 or hi >= n:
            continue
        window = [series[j][1] for j in range(lo, hi + 1)]
        if any(v is None for v in window):
            continue
        out[series[i][0]] = sum(window) / 5.0
    return out


def rolling5_skipna(daily_map, start_date, end_date, centered=True):
    """5-day calendar window averaging non-missing observations (no interpolation)."""
    n_days = (end_date - start_date).days + 1
    dates = [start_date + dt.timedelta(days=i) for i in range(n_days)]
    vals = [daily_map[d][0] if d in daily_map else None for d in dates]
    out = {}
    for i, d in enumerate(dates):
        lo, hi = (i - 2, i + 2) if centered else (i - 4, i)
        if lo < 0 or hi >= n_days:
            continue
        ws = [vals[j] for j in range(lo, hi + 1) if vals[j] is not None]
        if ws:
            out[d] = sum(ws) / len(ws)
    return out


def mean_std(vals, ddof=1):
    n = len(vals)
    m = sum(vals) / n
    var = sum((x - m) ** 2 for x in vals) / (n - ddof)
    return m, math.sqrt(var)


def fmt_round2(x):
    return f"{x:.2f}"


def fmt_trunc2(x):
    # Truncate toward zero to 2 decimals
    sign = -1 if x < 0 else 1
    t = math.floor(abs(x) * 100.0 + 1e-12) / 100.0
    return f"{sign * t:.2f}"


def jja_z_stats(rm, clim_fn, year=2023):
    zs = []
    sigs = []
    d = dt.date(year, 6, 1)
    end = dt.date(year, 8, 31)
    min_z = (1e9, None)
    while d <= end:
        if d in rm:
            key = clim_fn(d)
            if key is not None:
                m, s = key
                z = (rm[d] - m) / s
                zs.append(z)
                sigs.append(s)
                if z < min_z[0]:
                    min_z = (z, d)
        d += dt.timedelta(days=1)
    return sum(zs) / len(zs), sum(sigs) / len(sigs), min_z[0], min_z[1], len(zs)


def make_self_clim(rm, y0, y1, align="doy", ddof=1):
    buckets = defaultdict(list)
    for d, v in rm.items():
        if y0 <= d.year <= y1:
            key = d.timetuple().tm_yday if align == "doy" else (d.month, d.day)
            buckets[key].append(v)
    stats = {k: mean_std(vs, ddof=ddof) for k, vs in buckets.items() if len(vs) > ddof}
    def fn(d):
        key = d.timetuple().tm_yday if align == "doy" else (d.month, d.day)
        return stats.get(key)
    return fn, stats


def main():
    base = sys.argv[1]
    names = [
        "v3_daily_20240507.csv",
        "v3_daily_20250630.csv",
        "v3_clim_20240507.csv",
        "v3_m06_20240206.csv",
        "v3_m07_20240206.csv",
        "v3_m08_20240206.csv",
        "v4_daily.csv",
        "v4_clim.csv",
        "v4_m06.csv",
        "v4_m07.csv",
        "v4_m08.csv",
    ]
    print("=== 1. SHA-256 CHECKSUMS ===")
    hashes = {}
    for n in names:
        h = sha256_file(os.path.join(base, n))
        hashes[n] = h
        print(f"  {n:24s} {h}")
    print("  clim v3==v4 byte-identical:", hashes["v3_clim_20240507.csv"] == hashes["v4_clim.csv"])

    d_v3_nrt, dup_nrt = load_daily(os.path.join(base, "v3_daily_20240507.csv"))
    d_v3_fin, dup_fin = load_daily(os.path.join(base, "v3_daily_20250630.csv"))
    d_v4, dup_v4 = load_daily(os.path.join(base, "v4_daily.csv"))
    clim_nsidc = load_clim(os.path.join(base, "v3_clim_20240507.csv"))

    def nsidc_clim_fn(d):
        return clim_nsidc.get(d.timetuple().tm_yday)

    print("\n=== 2. V3 (2024-05-07 NRT) DAILY RECOMPUTATION ===")
    s_interp = build_series(d_v3_nrt, min(d_v3_nrt), max(d_v3_nrt), interp=True)
    s_raw = build_series(d_v3_nrt, min(d_v3_nrt), max(d_v3_nrt), interp=False)
    for label, ser, cent in [
        ("interp_centered", s_interp, True),
        ("interp_trailing", s_interp, False),
        ("raw_centered", s_raw, True),
        ("raw_trailing", s_raw, False),
    ]:
        rm = rolling5(ser, centered=cent)
        mz, ms, mnz, mnd, n = jja_z_stats(rm, nsidc_clim_fn, 2023)
        print(f"  NSIDC clim [{label:16s}]: n={n}, mean_z={mz:.4f} (rnd {mz:.2f}), mean_sig={ms:.4f}, min_z={mnz:.4f} on {mnd}")

    # July 23-26 valley for interp_centered
    rm_ic = rolling5(s_interp, centered=True)
    valley = []
    for day in (23, 24, 25, 26, 27):
        d = dt.date(2023, 7, day)
        m, s = nsidc_clim_fn(d)
        valley.append(f"07-{day}:{(rm_ic[d]-m)/s:.4f}")
    print("  NSIDC clim valley (interp_centered):", " ".join(valley))

    # Self-computed clim min/max (1981-2010 centered) & NSIDC clim min/max
    _, sc_stats = make_self_clim(rm_ic, 1981, 2010, align="doy", ddof=1)
    sc_means = [v[0] for v in sc_stats.values()]
    ns_means = [v[0] for v in clim_nsidc.values()]
    print(f"  1981-2010 clim min/max: self(ic)={min(sc_means):.3f}/{max(sc_means):.3f} | NSIDC={min(ns_means):.3f}/{max(ns_means):.3f}")

    # Feb/Jan-Mar min 2023 vs 2022
    for yr in (2022, 2023):
        sub_rm = [(v, d) for d, v in rm_ic.items() if d.year == yr and d.month in (1, 2, 3)]
        sub_raw = [(v[0], d) for d, v in d_v3_nrt.items() if d.year == yr and d.month in (1, 2, 3)]
        mn_rm = min(sub_rm)
        mn_raw = min(sub_raw)
        print(f"  Jan-Mar min {yr}: 5d={mn_rm[0]:.3f} ({mn_rm[1]}), raw={mn_raw[0]:.3f} ({mn_raw[1]})")
    m22_rm = min(v for d, v in rm_ic.items() if d.year == 2022 and d.month in (1, 2, 3))
    m23_rm = min(v for d, v in rm_ic.items() if d.year == 2023 and d.month in (1, 2, 3))
    m22_raw = min(v[0] for d, v in d_v3_nrt.items() if d.year == 2022 and d.month in (1, 2, 3))
    m23_raw = min(v[0] for d, v in d_v3_nrt.items() if d.year == 2023 and d.month in (1, 2, 3))
    print(f"  2023 vs 2022 drop: 5d={(1 - m23_rm/m22_rm)*100:.2f}%, raw={(1 - m23_raw/m22_raw)*100:.2f}%")

    # Daily mean of July 2023
    jul23 = [v[0] for d, v in d_v3_nrt.items() if d.year == 2023 and d.month == 7]
    print(f"  July 2023 daily mean: {sum(jul23)/len(jul23):.4f} (n={len(jul23)})")

    print("\n=== 3. TABLE 2: 16 COMBINATIONS FOR THREE SELF-COMPUTED BASELINES ===")
    targets = {"81-10": (-6.01, 0.40), "91-20": (-4.99, 0.50), "79-22": (-4.77, 0.51)}
    any_rnd_all3 = False
    any_trn_all3 = False
    for interp in (True, False):
        ser = s_interp if interp else s_raw
        for cent in (True, False):
            rm = rolling5(ser, centered=cent)
            for align in ("doy", "mmdd"):
                for ddof in (1, 0):
                    row_res = {}
                    for lbl, y0, y1 in [("81-10", 1981, 2010), ("91-20", 1991, 2020), ("79-22", 1979, 2022)]:
                        fn, _ = make_self_clim(rm, y0, y1, align=align, ddof=ddof)
                        mz, ms, _, _, _ = jja_z_stats(rm, fn, 2023)
                        row_res[lbl] = (mz, ms)
                    ok_rnd = all(fmt_round2(row_res[k][0]) == fmt_round2(targets[k][0]) for k in targets)
                    ok_trn = all(fmt_trunc2(row_res[k][0]) == fmt_round2(targets[k][0]) for k in targets)
                    if ok_rnd:
                        any_rnd_all3 = True
                    if ok_trn:
                        any_trn_all3 = True
                    print(
                        f"  interp={str(interp):5s} cent={str(cent):5s} align={align:4s} ddof={ddof} | "
                        f"81-10:{row_res['81-10'][0]:+.4f}({row_res['81-10'][1]:.3f}) "
                        f"91-20:{row_res['91-20'][0]:+.4f}({row_res['91-20'][1]:.3f}) "
                        f"79-22:{row_res['79-22'][0]:+.4f}({row_res['79-22'][1]:.3f}) | "
                        f"all3_rnd={ok_rnd} all3_trn={ok_trn}"
                    )
    print(f"  ANY combo matches all 3 (rounding): {any_rnd_all3}; (truncation): {any_trn_all3}")

    print("  [Check: calendar-window skipna (no interpolation) for comparison]")
    for cent in (True, False):
        rm_sn = rolling5_skipna(d_v3_nrt, min(d_v3_nrt), max(d_v3_nrt), centered=cent)
        for align in ("doy", "mmdd"):
            for ddof in (1, 0):
                row_res = {}
                for lbl, y0, y1 in [("81-10", 1981, 2010), ("91-20", 1991, 2020), ("79-22", 1979, 2022)]:
                    fn, _ = make_self_clim(rm_sn, y0, y1, align=align, ddof=ddof)
                    mz, ms, _, _, _ = jja_z_stats(rm_sn, fn, 2023)
                    row_res[lbl] = (mz, ms)
                print(
                    f"    skipna cent={str(cent):5s} align={align:4s} ddof={ddof} | "
                    f"81-10:{row_res['81-10'][0]:+.4f}({row_res['81-10'][1]:.3f}) "
                    f"91-20:{row_res['91-20'][0]:+.4f}({row_res['91-20'][1]:.3f}) "
                    f"79-22:{row_res['79-22'][0]:+.4f}({row_res['79-22'][1]:.3f})"
                )

    print("\n=== 4. MONTHLY TABLE 1, JULY STATS, AND 1966 RANK (V3 2024-02-06) ===")
    def analyze_monthly(prefix, suffix, label):
        m6 = load_monthly(os.path.join(base, f"{prefix}06{suffix}.csv"))
        m7 = load_monthly(os.path.join(base, f"{prefix}07{suffix}.csv"))
        m8 = load_monthly(os.path.join(base, f"{prefix}08{suffix}.csv"))
        years = sorted(set(m6) & set(m7) & set(m8))
        jja = {y: (m6[y] + m7[y] + m8[y]) / 3.0 for y in years if y <= 2023}
        base_81_10 = sum(jja[y] for y in range(1981, 2011)) / 30.0
        print(f"  [{label}] JJA 1981-2010 mean={base_81_10:.6f}")
        ranked = sorted(jja.items(), key=lambda kv: kv[1])
        for y, val in ranked[:5]:
            print(f"    {y}: ext={val:.6f} (rnd {val:.2f}), anom={val-base_81_10:+.6f} (rnd {val-base_81_10:+.2f})")
        # 2014 positive anomaly and 2x ratios
        a23 = jja[2023] - base_81_10
        a22 = ranked[1][1] - base_81_10
        a14 = jja[2014] - base_81_10
        print(f"    2014 anom={a14:+.6f}; ratio 2023/2022={a23/a22:.3f}; ratio |2023|/|2014|={abs(a23)/abs(a14):.3f}")
        # 1966 rank (15.5)
        below = sum(1 for y, val in jja.items() if val < 15.5)
        print(f"    1979-2023 years < 15.5: {below} -> 1966 rank = {below + 1}")
        # July stats
        j_81_10 = sum(m7[y] for y in range(1981, 2011)) / 30.0
        j_91_20 = sum(m7[y] for y in range(1991, 2021)) / 30.0
        j_79_22 = sum(m7[y] for y in range(1979, 2023)) / len(range(1979, 2023))
        j23 = m7[2023]
        print(f"    July 2023={j23:.2f}; vs 81-10({j_81_10:.4f}): miss={j_81_10-j23:.4f} ({(j23-j_81_10)/j_81_10*100:.2f}%)")
        print(f"      vs 91-20({j_91_20:.4f}): {(j23-j_91_20)/j_91_20*100:.2f}% | vs 79-22({j_79_22:.4f}): {(j23-j_79_22)/j_79_22*100:.2f}%")

    analyze_monthly("v3_m", "_20240206", "V3 2024-02-06")
    analyze_monthly("v4_m", "", "V4 current")

    print("\n=== 5. VERSION DIFFS (V3 2024-05-07 vs V3 2025-06-30 vs V4) ===")
    for lbl, other, dup_o in [("v3_20250630", d_v3_fin, dup_fin), ("v4", d_v4, dup_v4)]:
        d1 = {k for k in d_v3_nrt if k.year <= 2023}
        d2 = {k for k in other if k.year <= 2023}
        only1 = sorted(d1 - d2)
        only2 = sorted(d2 - d1)
        common_78_22 = sorted(k for k in (d1 & d2) if k.year <= 2022)
        diff_78_22 = sum(1 for k in common_78_22 if abs(d_v3_nrt[k][0] - other[k][0]) > 1e-12)
        common_23 = sorted(k for k in (d1 & d2) if k.year == 2023)
        diffs_23 = [other[k][0] - d_v3_nrt[k][0] for k in common_23]
        src_nrt_23 = sorted(set(re.findall(r"NSIDC-\d+\.\d+", " ".join(d_v3_nrt[k][1] for k in common_23))))
        src_oth_23 = sorted(set(re.findall(r"NSIDC-\d+\.\d+", " ".join(other[k][1] for k in common_23))))
        print(f"  v3_20240507 vs {lbl} (<=2023): dups={dup_nrt}/{dup_o}, only_in_nrt={len(only1)}, only_in_oth={len(only2)}")
        print(f"    1978-2022 common={len(common_78_22)}, differing={diff_78_22}")
        print(f"    2023 common={len(common_23)}, mean(oth-nrt)={sum(diffs_23)/len(diffs_23):+.4f}, max_abs={max(abs(x) for x in diffs_23):.4f}")
        print(f"    2023 source products: nrt={src_nrt_23} vs {lbl}={src_oth_23}")

    print("\n=== 6. V4 CURRENT DAILY RECOMPUTATION ===")
    s_v4 = build_series(d_v4, min(d_v4), max(d_v4), interp=True)
    rm_v4 = rolling5(s_v4, centered=True)
    mz4, ms4, mnz4, mnd4, n4 = jja_z_stats(rm_v4, nsidc_clim_fn, 2023)
    print(f"  V4 NSIDC clim (interp_centered): n={n4}, mean_z={mz4:.4f} (rnd {mz4:.2f}), min_z={mnz4:.4f} on {mnd4}")
    m22_v4 = min(v for d, v in rm_v4.items() if d.year == 2022 and d.month in (1, 2, 3))
    m23_v4 = min(v for d, v in rm_v4.items() if d.year == 2023 and d.month in (1, 2, 3))
    print(f"  V4 Jan-Mar min: 2022={m22_v4:.3f}, 2023={m23_v4:.3f}, drop={(1-m23_v4/m22_v4)*100:.2f}%")


if __name__ == "__main__":
    main()
