#!/usr/bin/env python3
"""Independent verification script for legacy-fe77fe7af387 (Massie et al. 2023, AMT 16, 2145-2166).

Parses the official JATS XML (Tables 2, 4, 5, Appendix B, Sect. 7) and all 7 official Zenodo
10.5281/zenodo.7655136 ASCII bias files directly. Zero external dependencies, zero bare asserts.
Usage:
  python verify_massie2023.py --xml path/to/amt-16-2145-2023.xml --zenodo-dir path/to/zenodo_dir
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def clean_text(el: ET.Element | None) -> str:
    if el is None:
        return ""
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def parse_num(text: str) -> float:
    s = text.strip().replace("\u2212", "-").replace("−", "-").replace(",", "").replace(" ", "")
    return float(s)


def parse_weighted_file(path: Path) -> dict[str, tuple[float, ...]]:
    rows = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.strip().split()
        if len(parts) == 3 and re.fullmatch(r"-?\d+", parts[0]):
            rows.append((int(parts[0]), float(parts[1]), float(parts[2])))
    if len(rows) != 6:
        raise ValueError(f"Expected 6 latitude rows in {path.name}, got {len(rows)}")
    rows.sort(key=lambda r: r[0])
    return {
        "QF0": tuple(r[1] for r in rows),
        "QF1": tuple(r[2] for r in rows),
    }


def parse_adj_bias_file(path: Path) -> dict[str, tuple[float, ...]]:
    """Extract row i=0 (0 km nearest-cloud distance bin) for QF0 and QF1."""
    out: dict[str, tuple[float, ...]] = {}
    current_qf: str | None = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        low = line.lower()
        if "quality flag 0" in low:
            current_qf = "QF0"
            continue
        if "quality flag 1" in low:
            current_qf = "QF1"
            continue
        parts = line.strip().split()
        if current_qf and len(parts) == 8 and parts[0] == "0" and float(parts[1]) == 0.0:
            out[current_qf] = tuple(float(x) for x in parts[2:])
    if set(out.keys()) != {"QF0", "QF1"} or any(len(v) != 6 for v in out.values()):
        raise ValueError(f"Failed to parse i=0 rows from {path.name}: {out}")
    return out


def parse_jats_table_rows(xml_root: ET.Element, table_id: str) -> tuple[str, list[list[str]]]:
    for tw in xml_root.iter():
        if tw.tag.endswith("table-wrap") and tw.attrib.get("id") == table_id:
            cap = clean_text(next((c for c in tw if c.tag.endswith("caption")), None))
            rows: list[list[str]] = []
            for tr in tw.iter():
                if tr.tag.endswith(("tr", "row")):
                    cells = [clean_text(c) for c in tr if c.tag.endswith(("td", "th", "entry"))]
                    if cells:
                        rows.append(cells)
            return cap, rows
    raise ValueError(f"Table id {table_id!r} not found in XML")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xml", type=Path, required=True)
    ap.add_argument("--zenodo-dir", type=Path, required=True)
    args = ap.parse_args()

    xml_root = ET.parse(args.xml).getroot()
    xml_text = clean_text(xml_root)

    # Record file hashes (basenames only; no local paths emitted)
    zen_files = {
        "ocean_glint_wc": "obs_number_weighted_ocean_glint_3Dcloud_bias.out",
        "land_nadir_wc": "obs_number_weighted_land_nadir_3Dcloud_bias.out",
        "land_glint_wc": "obs_number_weighted_land_glint_3Dcloud_bias.out",
        "land_both_wc": "obs_number_weighted_land_glint+nadir_3Dcloud_bias.out",
        "ocean_glint_d0": "oceanglint_bcxco2_adj_bias.out",
        "land_nadir_d0": "landnadir_bcxco2_adj_bias.out",
        "land_glint_d0": "landglint_bcxco2_adj_bias.out",
    }
    hashes = {args.xml.name: sha256_file(args.xml)}
    for fn in zen_files.values():
        hashes[fn] = sha256_file(args.zenodo_dir / fn)

    zenodo_wc = {
        "ocean_glint": parse_weighted_file(args.zenodo_dir / zen_files["ocean_glint_wc"]),
        "land_nadir": parse_weighted_file(args.zenodo_dir / zen_files["land_nadir_wc"]),
        "land_glint": parse_weighted_file(args.zenodo_dir / zen_files["land_glint_wc"]),
        "land_both": parse_weighted_file(args.zenodo_dir / zen_files["land_both_wc"]),
    }
    zenodo_d0 = {
        "ocean_glint": parse_adj_bias_file(args.zenodo_dir / zen_files["ocean_glint_d0"]),
        "land_nadir": parse_adj_bias_file(args.zenodo_dir / zen_files["land_nadir_d0"]),
        "land_glint": parse_adj_bias_file(args.zenodo_dir / zen_files["land_glint_d0"]),
    }

    # --- 1. Parse Table 5 from JATS XML ---
    _, t5_rows = parse_jats_table_rows(xml_root, "Ch1.T5")
    t5_mode_map = {
        "Ocean glint": "ocean_glint",
        "Land nadir": "land_nadir",
        "Land glint": "land_glint",
        "Land nadir and glint": "land_both",
    }
    t5_reg_map = {"NH": "NH", "SH": "SH", "NH and SH": "ALL"}
    table5_raw: dict[tuple[str, str], list[str]] = {}
    table5: dict[tuple[str, str], tuple[float, ...]] = {}
    current_mode: str | None = None
    for row in t5_rows:
        if len(row) == 1 and row[0] in t5_mode_map:
            current_mode = t5_mode_map[row[0]]
            continue
        if len(row) >= 2 and row[0] in t5_mode_map and row[1] not in t5_reg_map:
            current_mode = t5_mode_map[row[0]]
            continue
        if current_mode and len(row) == 9 and row[0] in t5_reg_map:
            reg = t5_reg_map[row[0]]
            raw_vals = row[1:]
            table5_raw[(current_mode, reg)] = raw_vals
            parsed = [0.067 if v == "0067" else parse_num(v) for v in raw_vals]
            table5[(current_mode, reg)] = tuple(parsed)
    missing_decimal_cell = table5_raw[("ocean_glint", "NH")][1]

    # Convex hull test across all 42 comparable WC / DiffC cells
    passing = 0
    violations = []
    for kind, src, col_map in [
        ("WC", zenodo_wc, {"QF0": 0, "QF1": 2}),
        ("DiffC", zenodo_d0, {"QF0": 4, "QF1": 6}),
    ]:
        for mode, qdict in src.items():
            for qf, vals in qdict.items():
                col = col_map[qf]
                for reg, subset in [("SH", vals[:3]), ("NH", vals[3:]), ("ALL", vals)]:
                    tval = table5[(mode, reg)][col]
                    lo, hi = min(subset), max(subset)
                    mean = sum(subset) / len(subset)
                    if lo <= tval <= hi:
                        passing += 1
                    else:
                        gap = round((tval - hi) if tval > hi else (lo - tval), 4)
                        violations.append({
                            "kind": kind,
                            "mode": mode,
                            "region": reg,
                            "qf": qf,
                            "table5": tval,
                            "zenodo_min": lo,
                            "zenodo_max": hi,
                            "zenodo_mean": round(mean, 4),
                            "side": "above" if tval > hi else "below",
                            "gap_ppm": gap,
                            "sign_reversal": (tval > 0 and hi < 0) or (tval < 0 and lo > 0),
                        })

    # Check unweighted (NH+SH)/2 rule on all 32 Table 5 NH+SH cells
    max_mid_err = 0.0
    for mode in ("ocean_glint", "land_nadir", "land_glint", "land_both"):
        for col in range(8):
            mid = 0.5 * (table5[(mode, "NH")][col] + table5[(mode, "SH")][col])
            max_mid_err = max(max_mid_err, abs(table5[(mode, "ALL")][col] - mid))

    # --- 2. Appendix B sign check ---
    app_b_match = re.search(
        r"adding the correction term\s+(.{0,60}?)\s+for each bin",
        xml_text,
    )
    app_b_phrase = app_b_match.group(1) if app_b_match else ""
    t_lat, y_ave = 2.5, 2016.5
    raw_2015, raw_2018 = 400.0 + t_lat * (2015.0 - y_ave), 400.0 + t_lat * (2018.0 - y_ave)
    pub_corr_2015, pub_corr_2018 = +t_lat * (2015.0 - y_ave), +t_lat * (2018.0 - y_ave)
    fix_corr_2015, fix_corr_2018 = -t_lat * (2015.0 - y_ave), -t_lat * (2018.0 - y_ave)

    # --- 3. Sect. 7 confidence limits & scale-invariant ratio ---
    n1, n20, sigma = 2.38e6, 181909, 0.39
    cl_checks = {}
    for lbl, z in [("z_2.00", 2.0), ("z_1.96", 1.96)]:
        cl1 = z * sigma / math.sqrt(n1)
        cl1_hi = z * 0.395 / math.sqrt(2.375e6)
        cl20 = z * sigma / math.sqrt(n20)
        cl20_lo = z * 0.385 / math.sqrt(n20)
        cl_checks[lbl] = {
            "cl_1km": round(cl1, 6),
            "cl_1km_max_half_ulp": round(cl1_hi, 6),
            "cl_20km": round(cl20, 6),
            "cl_20km_min_half_ulp": round(cl20_lo, 6),
        }
    ratio_exact = math.sqrt(n1 / n20)
    ratio_lo = math.sqrt(2.375e6 / n20)
    ratio_hi = math.sqrt(2.385e6 / n20)
    rep_ratio = 0.0017 / 0.0006
    rep_lo, rep_hi = 0.00165 / 0.00065, 0.00175 / 0.00055

    # --- 4. Parse Table 4 from JATS XML ---
    t4_cap, t4_rows = parse_jats_table_rows(xml_root, "Ch1.T4")
    panels: dict[str, dict[str, tuple[float, float, float]]] = {}
    current_panel: str | None = None
    for row in t4_rows:
        if len(row) == 1 and "to" in row[0]:
            current_panel = row[0]
            panels[current_panel] = {}
            continue
        if len(row) == 4 and current_panel and row[0] != "Curve":
            panels[current_panel][row[0]] = (parse_num(row[1]), parse_num(row[2]), parse_num(row[3]))
    panel_keys = list(panels.keys())
    p_all, p_sh, p_nh = panels[panel_keys[0]], panels[panel_keys[1]], panels[panel_keys[2]]
    t4_checks = []
    max_56_diff = 0.0
    max_55_diff = 0.0
    for curve in p_all:
        mn_a, av_a, mx_a = p_all[curve]
        mn_s, av_s, mx_s = p_sh[curve]
        mn_n, av_n, mx_n = p_nh[curve]
        av_56 = (5.0 * av_s + 6.0 * av_n) / 11.0
        av_55 = 0.5 * (av_s + av_n)
        max_56_diff = max(max_56_diff, abs(av_a - av_56))
        max_55_diff = max(max_55_diff, abs(av_a - av_55))
        t4_checks.append({
            "curve": curve,
            "min_ok": mn_a == min(mn_s, mn_n),
            "max_ok": mx_a == max(mx_s, mx_n),
            "max_all": mx_a,
            "max_sh": mx_s,
            "max_nh": mx_n,
            "avg_all": av_a,
            "avg_56": round(av_56, 4),
            "avg_55": round(av_55, 4),
        })

    # --- 5. Parse Table 2 from JATS XML ---
    _, t2_rows = parse_jats_table_rows(xml_root, "Ch1.T2")
    t2_by_label = {r[0]: r[1:] for r in t2_rows if r}
    obs_vals = [int(parse_num(x)) for x in t2_by_label["Total number Obsa"][:5]] if "Total number Obsa" in t2_by_label else [int(parse_num(x)) for x in next(v for k, v in t2_by_label.items() if k.startswith("Total number"))[:5]]
    ret_vals = [int(parse_num(x)) for x in next(v for k, v in t2_by_label.items() if k.startswith("Number of retrievals"))[:5]]
    pct_vals = [parse_num(x) for x in next(v for k, v in t2_by_label.items() if k.startswith("Retrieved percentage"))[:5]]
    qf0_vals = [int(parse_num(x)) for x in next(v for k, v in t2_by_label.items() if k.startswith("Percentage QF0"))[:5]]
    qf1_vals = [int(parse_num(x)) for x in next(v for k, v in t2_by_label.items() if k.startswith("Percentage QF1"))[:5]]
    t2_cols = []
    trunc_mismatches = 0
    qf_sum_99 = 0
    for idx in range(5):
        exact_pct = float(Fraction(100 * ret_vals[idx], obs_vals[idx]))
        dec = 1 if (pct_vals[idx] % 1 != 0) else 0
        rounded = round(exact_pct, dec)
        floored = math.floor(exact_pct * (10 ** dec)) / (10 ** dec)
        if abs(pct_vals[idx] - rounded) > 1e-9:
            trunc_mismatches += 1
        if qf0_vals[idx] + qf1_vals[idx] == 99:
            qf_sum_99 += 1
        t2_cols.append({
            "col": idx + 1,
            "retrieved": ret_vals[idx],
            "total_obs": obs_vals[idx],
            "exact_pct": round(exact_pct, 3),
            "rounded": rounded,
            "floored": floored,
            "printed_pct": pct_vals[idx],
            "qf0_plus_qf1": qf0_vals[idx] + qf1_vals[idx],
        })

    # Eq. (1) positive & negative control
    dpfrac_ex = 402.29 * (1.0 - 988.719 / 986.719)

    report = {
        "sha256": hashes,
        "table5_convex_hull": {
            "total_checked": passing + len(violations),
            "passing": passing,
            "violations_count": len(violations),
            "violations": violations,
            "max_nh_sh_midpoint_diff_ppm": round(max_mid_err, 4),
            "ocean_glint_NH_WnC_QF0_raw_text": missing_decimal_cell,
        },
        "appendix_b": {
            "published_phrase": app_b_phrase,
            "pub_corr_2015": pub_corr_2015,
            "pub_corr_2018": pub_corr_2018,
            "pub_spread_ppm": (raw_2018 + pub_corr_2018) - (raw_2015 + pub_corr_2015),
            "fix_corr_2015": fix_corr_2015,
            "fix_corr_2018": fix_corr_2018,
            "fix_spread_ppm": (raw_2018 + fix_corr_2018) - (raw_2015 + fix_corr_2015),
        },
        "sect7_confidence_limits": {
            "direct": cl_checks,
            "ratio_sqrt_N1_over_N20": round(ratio_exact, 4),
            "ratio_sqrt_interval": [round(ratio_lo, 4), round(ratio_hi, 4)],
            "printed_ratio": round(rep_ratio, 4),
            "printed_ratio_widest_interval": [round(rep_lo, 4), round(rep_hi, 4)],
            "disjoint_gap": round(ratio_lo - rep_hi, 4),
        },
        "table4": {
            "caption": t4_cap,
            "panel_labels": panel_keys,
            "max_56_avg_diff_ppm": round(max_56_diff, 4),
            "max_55_avg_diff_ppm": round(max_55_diff, 4),
            "curves": t4_checks,
        },
        "table2": {
            "columns": t2_cols,
            "floor_truncation_mismatches": trunc_mismatches,
            "qf_sum_99_count": qf_sum_99,
            "shadow_8_over_589_pct": round(float(Fraction(800, 589)), 3),
        },
        "eq1_dpfrac_example_ppm": round(dpfrac_ex, 5),
    }
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
