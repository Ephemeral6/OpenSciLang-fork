"""Independent verification script for OpenSciLang pool/legacy-1bf9b0b8eb71.

Verifies Pashayi, Satari & Momeni Shahraki (2025, AMT 18, 1415-1439;
doi:10.5194/amt-18-1415-2025) from the official Copernicus JATS XML
(amt-18-1415-2025.xml, SHA-256 0042a4fa234bd32c...) and independent
analytical/statistical calculations. Does not render PDFs or parse the
Supplement PDF. Set SEVIRI_DATA_DIR to the folder containing the XML.
"""

from __future__ import annotations

from fractions import Fraction as F
import hashlib
import json
import math
import os
import pathlib
import re
import xml.etree.ElementTree as ET

DATA_DIR = pathlib.Path(os.environ.get("SEVIRI_DATA_DIR", "."))


def half_ulp(s: str) -> float:
    return 0.5 if "." not in s else 0.5 * (10.0 ** (-len(s.split(".")[1])))


def parse_table4_xml(xml_text: str) -> list[dict]:
    m = re.search(r'<table-wrap id="Ch1\.T4".*?</table-wrap>', xml_text, re.S)
    if not m:
        raise RuntimeError("Table 4 not found in XML")
    # Parse table rows cleanly
    rows = re.findall(r"<tr[^>]*>(.*?)</tr>", m.group(0), re.S)
    stations: dict[str, dict] = {}
    # Table 4 has two side-by-side 6-column panels
    cur_left = cur_right = None
    for row in rows:
        cells = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", c)).strip().replace("−", "-") for c in re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)]
        if len(cells) < 6:
            continue
        # Handle left half (6 cols) and optional right half (6 cols)
        for offset in (0, 6):
            if len(cells) < offset + 6:
                continue
            cid, loc, n_s, lyr, mae, rmse, bias = (
                cells[offset:offset + 7] if len(cells) >= offset + 7 else [""] + cells[offset:offset + 6]
            )
            # Detect 14-col layout
            break
    # Better: parse XML with ElementTree keeping rowspan
    # Parse full XML snippet after removing unbound prefixes
    frag = re.sub(r'\s+xmlns(?::\w+)?="[^"]+"', "", m.group(0))
    frag = re.sub(r"<(/?)([a-zA-Z0-9]+):", r"<\1", frag)
    frag = re.sub(r"\s([a-zA-Z0-9]+):([a-zA-Z0-9]+)=\"", r" \2=\"", frag)
    root = ET.fromstring(frag)
    tbody = root.find(".//tbody")
    def txt(el):
        return re.sub(r"\s+", " ", "".join(el.itertext())).strip().replace("−", "-")
    # Expand rowspan/colspan into a grid
    grid: list[list[str]] = []
    pending: dict[tuple[int, int], str] = {}
    for ri, tr in enumerate(tbody.findall("row") or tbody.findall("tr")):
        row_vals: list[str] = []
        ci = 0
        for td in (tr.findall("entry") or tr.findall("td")):
            while (ri, ci) in pending:
                row_vals.append(pending.pop((ri, ci)))
                ci += 1
            v = txt(td)
            rs = int(td.attrib.get("morerows", "0")) + 1 if "morerows" in td.attrib else int(td.attrib.get("rowspan", "1"))
            cs = int(td.attrib.get("colspan", "1"))
            for rj in range(1, rs):
                for cj in range(cs):
                    pending[(ri + rj, ci + cj)] = v
            for cj in range(cs):
                row_vals.append(v)
                ci += 1
        while (ri, ci) in pending:
            row_vals.append(pending.pop((ri, ci)))
            ci += 1
        grid.append(row_vals)
    records = []
    ncols = max(len(r) for r in grid)
    half = ncols // 2
    for r in grid:
        for base in (0, half):
            sub = r[base:base + half]
            if len(sub) == 7 and re.fullmatch(r"[A-Z]{3}", sub[0]):
                records.append({
                    "id": sub[0], "n": int(sub[2]), "layer": sub[3],
                    "mae": sub[4], "rmse": sub[5], "bias": sub[6],
                })
    return records


def main() -> None:
    xml_path = DATA_DIR / "amt-18-1415-2025.xml"
    xml_text = xml_path.read_text("utf-8")
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml_text))

    # CE1: Planck inversion on Table 1
    h_si, c_si, k_si = 6.62607015e-34, 2.99792458e8, 1.380649e-23
    c1_si, c2_si = 2.0 * h_si * c_si**2, h_si * c_si / k_si
    c1_eum, c2_eum = c1_si * 1e11, c2_si * 100.0
    table1 = [
        (4, "IR 3.9", 2567.330, 0.9956, 3.410),
        (5, "WV 6.2", 1598.103, 0.9962, 2.218),
        (6, "WV 7.3", 1362.081, 0.9991, 0.478),
        (7, "IR 8.7", 1149.069, 0.9996, 0.179),
        (8, "IR 9.7", 1034.343, 0.9999, 0.060),
        (9, "IR 10.8", 930.647, 0.9983, 0.625),
        (10, "IR 12.0", 839.660, 0.9988, 0.397),
        (11, "IR 13.4", 752.387, 0.9981, 0.578),
    ]
    t_true = 290.0
    ce1_errs = {}
    for ch, cid, vc, a, b in table1:
        t_eff = a * t_true + b
        r_bar = c1_eum * vc**3 / (math.exp(c2_eum * vc / t_eff) - 1.0)
        tb_corr = (c2_eum * vc) / (a * math.log(c1_eum * vc**3 / r_bar + 1.0)) - b / a
        tb_ln = (c2_eum * vc) / (a * math.log(c1_eum * vc**3 / r_bar) + 1.0) - b / a
        tb_l10 = (c2_eum * vc) / (a * math.log10(c1_eum * vc**3 / r_bar) + 1.0) - b / a
        tb_si = (c2_si * vc) / (a * math.log(c1_si * vc**3 / r_bar + 1.0)) - b / a
        ce1_errs[cid] = {
            "corr_err_K": round(tb_corr - t_true, 12),
            "ln_err_K": round(tb_ln - t_true, 2),
            "log10_err_K": round(tb_l10 - t_true, 2),
            "raw_si_K": float(f"{tb_si:.2e}"),
        }

    # CE2: Cloud mask & CAD score
    cad_domain = set(range(-100, 101))
    hi_aer = set(range(-100, -19))
    unc = set(range(-19, 20))
    hi_cld = set(range(20, 101))
    sel = cad_domain - hi_aer

    # CE3: Table 3 sums & Sect. 4.1.3 sigma_y bounds
    sy_spr_xgb_hi = (0.0103 + 0.00005) / math.sqrt(1.0 - (0.901 + 0.0005))
    sy_spr_rf_lo = (0.0211 - 0.00005) / math.sqrt(1.0 - (0.97 - 0.005))
    sy_ann3_xgb_lo = (0.0134 - 0.00005) / math.sqrt(1.0 - (0.974 - 0.0005))
    sy_ann3_rf_hi = (0.010 + 0.0005) / math.sqrt(1.0 - (0.962 + 0.0005))

    # CE4: Parse Table 4 straight from JATS XML and pool
    t4_recs = parse_table4_xml(xml_text)
    t4_by_lyr: dict[str, list[dict]] = {}
    for rec in t4_recs:
        key = re.sub(r"\s+", "", rec["layer"])
        t4_by_lyr.setdefault(key, []).append(rec)
    fig8_xgb = {
        "AOD1.5": (0.012, 0.022, 0.007),
        "AOD3": (0.007, 0.012, 0.005),
        "AOD5": (0.007, 0.015, 0.005),
        "AOD10": (0.003, 0.005, 0.002),
    }
    ce4_pool = {}
    disjoint = []
    tot_n = 0
    for lyr in ("AOD1.5", "AOD3", "AOD5", "AOD10"):
        rs = t4_by_lyr.get(lyr, [])
        n_sum = sum(x["n"] for x in rs)
        if lyr == "AOD1.5":
            tot_n = n_sum
        mae_n = sum(x["n"] * float(x["mae"]) for x in rs) / n_sum * 1e-2
        mae_lo = sum(x["n"] * max(0.0, float(x["mae"]) - half_ulp(x["mae"])) for x in rs) / n_sum * 1e-2
        mae_hi = sum(x["n"] * (float(x["mae"]) + half_ulp(x["mae"])) for x in rs) / n_sum * 1e-2
        rmse_n = math.sqrt(sum(x["n"] * float(x["rmse"])**2 for x in rs) / n_sum) * 1e-2
        rmse_lo = math.sqrt(sum(x["n"] * max(0.0, float(x["rmse"]) - half_ulp(x["rmse"]))**2 for x in rs) / n_sum) * 1e-2
        rmse_hi = math.sqrt(sum(x["n"] * (float(x["rmse"]) + half_ulp(x["rmse"]))**2 for x in rs) / n_sum) * 1e-2
        bias_n = sum(x["n"] * float(x["bias"]) for x in rs) / n_sum * 1e-2
        bias_lo = sum(x["n"] * (float(x["bias"]) - half_ulp(x["bias"])) for x in rs) / n_sum * 1e-2
        bias_hi = sum(x["n"] * (float(x["bias"]) + half_ulp(x["bias"])) for x in rs) / n_sum * 1e-2
        f_mae, f_rmse, f_bias = fig8_xgb[lyr]
        d_list = []
        for mn, lo, hi, fv in (("RMSE", rmse_lo, rmse_hi, f_rmse), ("MAE", mae_lo, mae_hi, f_mae), ("Bias", bias_lo, bias_hi, f_bias)):
            if lo > fv + 0.0005 or hi < fv - 0.0005:
                d_list.append(mn)
                disjoint.append(f"{lyr}:{mn}")
        ce4_pool[lyr] = {
            "N": n_sum,
            "RMSE": [round(rmse_n, 5), round(rmse_lo, 5), round(rmse_hi, 5), f_rmse],
            "MAE": [round(mae_n, 5), round(mae_lo, 5), round(mae_hi, 5), f_mae],
            "Bias": [round(bias_n, 5), round(bias_lo, 5), round(bias_hi, 5), f_bias],
            "disjoint": d_list,
        }

    # Check HPB AOD5 in XML Table 4
    hpb_aod5 = [x for x in t4_by_lyr.get("AOD5", []) if x["id"] == "HPB"]

    # CE6 & paired Leon et al. (2020) Table 1
    r2_rep = 1.0 - (1.0 - 0.15) * (278.0 / 279.0)
    t_imp = math.sqrt(278.0 * r2_rep / (1.0 - r2_rep))
    se_imp = 0.71 / t_imp
    r2_from_001 = (71.0**2) / (71.0**2 + 278.0)

    out = {
        "xml_sha256_prefix": hashlib.sha256(xml_path.read_bytes()).hexdigest()[:16],
        "xml_quotes": {
            "cloud_mask_00_11_22": "00, 11, and 22" in plain,
            "cad_outside_m100_m20": "outside [ - 100 , - 20 ]" in plain,
            "rf_bootstrap_text": "each tree is built using a bootstrap sample" in plain,
            "table2_rf_bootstrap_false": "bootstrap [true, false] false" in plain,
            "table2_xgb_min_sample": "Min_sample split" in plain and "Min_sample leaf" in plain,
            "igra_025_grid": "0.25° × 0.25°" in plain and "IGRA" in plain,
            "sect412_10km_0075": "0.075 to 0.009 and 0.033 to 0.002" in plain and "in the 10 km layer" in plain,
            "warm_channels": "warm channels" in plain,
            "no_single_wavelength_532_or_1064": ("532 and 1064 nm" in plain),
        },
        "ce1_table1_290K": ce1_errs,
        "ce2": {
            "eq3_printed_00_11_22": [abs(0 - 2), abs(11 - 2), abs(22 - 2)],
            "eq3_alt_0_1_2": [abs(0 - 2), abs(1 - 2), abs(2 - 2)],
            "cad_selected_aer_unc_cld": [len(sel & hi_aer), len(sel & unc), len(sel & hi_cld)],
        },
        "ce3_xml": {
            "table3_train_sum": sum((6830, 9038, 12108, 9349)),
            "table3_test_sum": sum((2548, 4703, 7560, 3306)),
            "spring_aod15_sigma_y_ratio_min": round(sy_spr_rf_lo / sy_spr_xgb_hi, 2),
            "annual_aod3_sigma_y_ratio_min": round(sy_ann3_xgb_lo / sy_ann3_rf_hi, 2),
        },
        "ce4_table4_xml": {
            "records_parsed": len(t4_recs),
            "total_N": tot_n,
            "pooled": ce4_pool,
            "disjoint_count": len(disjoint),
            "disjoint_list": disjoint,
            "hpb_aod5": hpb_aod5,
        },
        "ce6_wavelength_ratio_532_1064": {str(a): round(2.0**a, 2) for a in (0.5, 1.0, 1.5, 2.0)},
        "leon_2020_table1": {"R2_rep": round(r2_rep, 4), "se_implied": round(se_imp, 3), "R2_from_SE001": round(r2_from_001, 4)},
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
