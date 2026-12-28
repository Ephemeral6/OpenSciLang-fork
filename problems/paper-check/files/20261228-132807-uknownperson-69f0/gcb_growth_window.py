#!/usr/bin/env python3
"""Independent test of the Global Carbon Budget decadal fossil CO2 growth-rate
window across GCB 2023 (primary test) and GCB 2024 (positive control).

Uses Robbie Andrew's public GCB 2023 / GCB 2024 CSV files (CC BY 4.0 mirror of
Global Carbon Project release tables). No large arrays; single-threaded.
"""
import argparse
import csv
import math
from pathlib import Path
import numpy as np


def load_csv(path):
    with open(path, encoding="utf-8-sig") as f:
        r = csv.DictReader(f)
        out = {}
        for row in r:
            yr = int(row["Year"])
            out[yr] = {k: (float(v) if v not in ("", "NA", None) else math.nan) for k, v in row.items() if k != "Year"}
    return out


def ols_slope_pct(years, vals):
    x = np.array(years, dtype=np.float64)
    y = np.log(np.array(vals, dtype=np.float64))
    xm = x.mean()
    slope = np.sum((x - xm) * (y - y.mean())) / np.sum((x - xm) ** 2)
    return 100.0 * float(slope)


def five_defs(series, y0, y1):
    """Compute the 5 candidate definitions for decade [y0, y1] (inclusive)."""
    yrs10 = list(range(y0, y1 + 1))
    yrs11 = list(range(y0 - 1, y1 + 1))
    v10 = [series[y] for y in yrs10]
    v11 = [series[y] for y in yrs11]
    ols10 = ols_slope_pct(yrs10, v10)
    cagr10 = 100.0 * ((v10[-1] / v10[0]) ** (1.0 / (len(v10) - 1)) - 1.0)
    mean9 = 100.0 * float(np.mean([(v10[i] / v10[i - 1]) - 1.0 for i in range(1, len(v10))]))
    ols11 = ols_slope_pct(yrs11, v11)
    cagr11 = 100.0 * ((v11[-1] / v11[0]) ** (1.0 / (len(v11) - 1)) - 1.0)
    return {
        "ols10": ols10,
        "cagr10": cagr10,
        "mean9": mean9,
        "ols11": ols11,
        "cagr11": cagr11,
    }


def r1(x):
    # Standard round-half-away-from-zero to 0.1
    return math.copysign(math.floor(abs(x) * 10.0 + 0.5) / 10.0, x)


def eval_targets(name, targets):
    """targets: list of (label, series, y0, y1, published)."""
    defs = ("ols10", "cagr10", "mean9", "ols11", "cagr11")
    hits = {d: 0 for d in defs}
    misses = {d: [] for d in defs}
    all_rounded = []
    print(f"\n=== {name} ({len(targets)} cells) ===")
    for label, ser, y0, y1, pub in targets:
        res = five_defs(ser, y0, y1)
        row_r = {d: r1(res[d]) for d in defs}
        all_rounded.append(row_r)
        parts = []
        for d in defs:
            ok = abs(row_r[d] - pub) < 1e-9
            if ok:
                hits[d] += 1
            else:
                misses[d].append(f"{label} {y0}-{y1}: {res[d]:+.3f}->{row_r[d]:+.1f} (pub {pub:+.1f})")
            parts.append(f"{d}={res[d]:+.3f}{'*' if ok else ' '}")
        print(f"  {label:24s} {y0}-{y1} [{pub:+4.1f}]: " + "  ".join(parts))

    print("  Summary matches (rounded to 0.1):")
    for d in defs:
        print(f"    {d:6s}: {hits[d]}/{len(targets)}")
    # Distinguishability: cells where ols11 differs from each other definition after rounding
    print("  Distinguishable cells (rounded value != ols11 rounded value):")
    for d in defs:
        if d == "ols11":
            continue
        nd = sum(1 for rr in all_rounded if abs(rr[d] - rr["ols11"]) > 1e-9)
        print(f"    {d:6s} vs ols11: {nd}/{len(targets)} cells differ")
    for d in ("ols11", "ols10"):
        if misses[d]:
            print(f"  Misses for {d}: " + "; ".join(misses[d]))


def build_gcb2023_series(d):
    s21 = load_csv(d / "s21_2023_FossilFuel_and_Cement_emissions_1959.csv")
    s41 = load_csv(d / "s41_2023_Carbonation.csv")
    s25 = load_csv(d / "s25_2023_Top_FF_emitters_abs.csv")
    # Schema check shows s21_2023 does NOT deduct cement carbonation sink
    # (2022: s21 = 37.1498 GtCO2 = sum(s76) = 37.1498; incl = s21 + s41 = 36.3530 = 9.9217 GtC).
    world_excl = {y: s21[y]["Emissions"] for y in s21}
    world_incl = {y: s21[y]["Emissions"] + s41[y]["Cement carbonation"] for y in s21 if y in s41}
    print(f"GCB 2023 check 2022: excl={world_excl[2022]:.4f} GtCO2 ({world_excl[2022]/3.664:.4f} GtC), carb={s41[2022]['Cement carbonation']:.4f}, incl={world_incl[2022]:.4f} GtCO2 ({world_incl[2022]/3.664:.4f} GtC)")
    reg = {k: {y: s25[y][k] for y in s25} for k in ("China", "India", "EU27", "USA")}
    return world_incl, world_excl, reg


def build_gcb2024_series(d):
    s21 = load_csv(d / "s21_2024_FossilFuel_and_Cement_emissions_1959.csv")
    s41 = load_csv(d / "s41_2024_Carbonation.csv")
    s25 = load_csv(d / "s25_2024_Top_FF_emitters_abs.csv")
    s77 = load_csv(d / "s77_2024_Emissions_by_Country_OECD.csv")
    # Note: schema check shows s21_2024 ALREADY deducts cement carbonation sink
    # (2023: s21 = 37.0073 GtCO2 = 10.1002 GtC; sum(s77) = 37.7916 = s21 - s41).
    world_incl = {y: s21[y]["Emissions"] for y in s21}
    world_excl = {y: s21[y]["Emissions"] - s41[y]["Cement carbonation"] for y in s21 if y in s41}
    print(f"GCB 2024 check 2023: excl={world_excl[2023]:.4f} GtCO2 ({world_excl[2023]/3.664:.4f} GtC), carb={s41[2023]['Cement carbonation']:.4f}, incl={world_incl[2023]:.4f} GtCO2 ({world_incl[2023]/3.664:.4f} GtC)")
    reg = {k: {y: s25[y][k] for y in s25} for k in ("China", "USA", "EU27", "India")}
    reg["OECD"] = {y: s77[y]["USA"] + s77[y]["OECD Europe"] + s77[y]["Japan"] + s77[y]["Rest of OECD"] for y in s77}
    reg["Non-OECD"] = {y: s77[y]["China"] + s77[y]["India"] + s77[y]["Russia"] + s77[y]["Rest of Non-OECD"] for y in s77}
    reg["IAS"] = {y: s77[y]["Bunkers"] for y in s77}
    reg["RoW_incl"] = {y: world_incl[y] - reg["China"][y] - reg["USA"][y] - reg["EU27"][y] - reg["India"][y] - reg["IAS"][y] for y in s77}
    reg["RoW_excl"] = {y: world_excl[y] - reg["China"][y] - reg["USA"][y] - reg["EU27"][y] - reg["India"][y] - reg["IAS"][y] for y in s77}
    return world_incl, world_excl, reg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    args = ap.parse_args()
    d = Path(args.data_dir)

    # Positive control: GCB 2024 Table 9 (18 cells)
    w24_in, w24_ex, r24 = build_gcb2024_series(d)
    t24 = [
        ("World (incl carb)", w24_in, 2004, 2013, 2.4),
        ("World (incl carb)", w24_in, 2014, 2023, 0.6),
        ("China", r24["China"], 2004, 2013, 7.5),
        ("China", r24["China"], 2014, 2023, 1.9),
        ("USA", r24["USA"], 2004, 2013, -1.4),
        ("USA", r24["USA"], 2014, 2023, -1.2),
        ("EU27", r24["EU27"], 2004, 2013, -1.8),
        ("EU27", r24["EU27"], 2014, 2023, -2.1),
        ("India", r24["India"], 2004, 2013, 6.4),
        ("India", r24["India"], 2014, 2023, 3.6),
        ("OECD", r24["OECD"], 2004, 2013, -0.9),
        ("OECD", r24["OECD"], 2014, 2023, -1.4),
        ("Non-OECD", r24["Non-OECD"], 2004, 2013, 4.9),
        ("Non-OECD", r24["Non-OECD"], 2014, 2023, 1.8),
        ("IAS", r24["IAS"], 2004, 2013, 2.6),
        ("IAS", r24["IAS"], 2014, 2023, -1.6),
        ("Rest of world (incl)", r24["RoW_incl"], 2004, 2013, 1.9),
        ("Rest of world (incl)", r24["RoW_incl"], 2014, 2023, 0.4),
    ]
    eval_targets("POSITIVE CONTROL: GCB 2024 Table 9 (World incl. carb)", t24)

    # Primary independent test: GCB 2023 Section 3.1.2 (10 published rates)
    w23_in, w23_ex, r23 = build_gcb2023_series(d)
    t23_in = [
        ("World (incl carb)", w23_in, 1960, 1969, 4.3),
        ("World (incl carb)", w23_in, 1970, 1979, 3.2),
        ("World (incl carb)", w23_in, 1980, 1989, 1.6),
        ("World (incl carb)", w23_in, 1990, 1999, 1.0),
        ("World (incl carb)", w23_in, 2000, 2009, 2.8),
        ("World (incl carb)", w23_in, 2013, 2022, 0.5),
        ("China", r23["China"], 2013, 2022, 1.6),
        ("India", r23["India"], 2013, 2022, 3.5),
        ("EU27", r23["EU27"], 2013, 2022, -1.7),
        ("USA", r23["USA"], 2013, 2022, -1.0),
    ]
    eval_targets("GCB 2023 Sec 3.1.2 (World INCL. cement carbonation sink)", t23_in)

    t23_ex = [
        ("World (excl carb)", w23_ex, 1960, 1969, 4.3),
        ("World (excl carb)", w23_ex, 1970, 1979, 3.2),
        ("World (excl carb)", w23_ex, 1980, 1989, 1.6),
        ("World (excl carb)", w23_ex, 1990, 1999, 1.0),
        ("World (excl carb)", w23_ex, 2000, 2009, 2.8),
        ("World (excl carb)", w23_ex, 2013, 2022, 0.5),
        ("China", r23["China"], 2013, 2022, 1.6),
        ("India", r23["India"], 2013, 2022, 3.5),
        ("EU27", r23["EU27"], 2013, 2022, -1.7),
        ("USA", r23["USA"], 2013, 2022, -1.0),
    ]
    eval_targets("GCB 2023 Sec 3.1.2 (World EXCL. cement carbonation sink)", t23_ex)

    # Also test GCB 2023 World 2000-2009 and 1960-1999 incl vs excl carbonation alone
    print("\n=== GCB 2023 World-only (6 decades) ===")
    eval_targets("GCB 2023 World-only (INCL carb)", t23_in[:6])
    eval_targets("GCB 2023 World-only (EXCL carb)", t23_ex[:6])


if __name__ == "__main__":
    main()
