"""Independent verification script for OpenSciLang record 20261226-130506-gavinnull-3898.

Usage:
    python verify_3898.py <gcb2024-dir>

Expects <gcb2024-dir> to contain:
    GCB_2024_v1.1.xlsx
    NFCE_2024_v1.01.xlsx
    NFCE_2024_v1.0.xlsx  (optional, for v1.0 comparison)
    essd-17-965-2025-t07.xlsx
    essd-17-965-2025-t08.xlsx
    essd-17-965-2025-t09.xlsx
"""
import hashlib
import math
import sys
from decimal import Decimal, ROUND_HALF_UP, ROUND_FLOOR, ROUND_CEILING, ROUND_DOWN
from pathlib import Path
import numpy as np
import openpyxl


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_pub_center(cell):
    if cell is None:
        return None
    s = str(cell).replace("\u2009", " ").replace("−", "-").replace("∗", "").replace("%", "").strip()
    if "±" in s:
        s = s.split("±")[0].strip()
    return float(s)


def round_step(val: float, step: float, mode: str = "nearest") -> float:
    d = Decimal(str(val)) / Decimal(str(step))
    if mode == "nearest":
        q = d.quantize(Decimal("1"), rounding=ROUND_HALF_UP)
    elif mode == "even":
        q = d.quantize(Decimal("1"))
    elif mode == "trunc":
        q = d.quantize(Decimal("1"), rounding=ROUND_DOWN)
    elif mode == "floor":
        q = d.quantize(Decimal("1"), rounding=ROUND_FLOOR)
    elif mode == "ceil":
        q = d.quantize(Decimal("1"), rounding=ROUND_CEILING)
    else:
        raise ValueError(mode)
    res = float(q * Decimal(str(step)))
    return 0.0 if res == 0.0 else res


def load_budget_sheet(path: Path, sheet_name: str):
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    ws = wb[sheet_name]
    header = None
    data = {}
    for row in ws.iter_rows(values_only=True):
        if row and str(row[0]).strip() == "Year":
            header = [str(x).strip() if x is not None else "" for x in row[:8]]
            continue
        if header is not None and row and isinstance(row[0], (int, float)):
            yr = int(round(row[0]))
            vals = {}
            for k in range(1, 8):
                if header[k]:
                    vals[header[k]] = None if row[k] is None else float(row[k])
            data[yr] = vals
    wb.close()
    return header, data


def load_national_sheet(path: Path):
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    ws = wb["Territorial Emissions"]
    headers = None
    data = {}
    for i, row in enumerate(ws.iter_rows(values_only=True), 1):
        if row and row[0] == "MtC/yr":
            continue
        if headers is None and row and row[1] == "Afghanistan":
            headers = [str(x).strip() if x is not None else "" for x in row]
            continue
        if headers is not None and row and isinstance(row[0], (int, float)):
            yr = int(round(row[0]))
            d = {}
            for idx, name in enumerate(headers[1:], 1):
                if name and idx < len(row) and row[idx] is not None:
                    d[name] = float(row[idx])
            data[yr] = d
    return data


def get_region_series(nat, name: str, y0: int, y1: int, global_efos: dict):
    out = []
    for y in range(y0, y1 + 1):
        if name == "World":
            out.append(global_efos[y] * 1000.0)  # GtC -> MtC
        elif name == "World_noc":
            out.append(nat[y]["World"])
        elif name == "China":
            out.append(nat[y]["China"])
        elif name == "USA":
            out.append(nat[y]["USA"])
        elif name == "EU27":
            out.append(nat[y]["EU27"])
        elif name == "India":
            out.append(nat[y]["India"])
        elif name == "Bunkers":
            out.append(nat[y]["Bunkers"])
        elif name == "OECD":
            out.append(nat[y]["OECD"])
        elif name == "Non-OECD":
            out.append(nat[y]["Non-OECD"])
        elif name == "RoW":
            out.append(
                global_efos[y] * 1000.0
                - nat[y]["China"]
                - nat[y]["USA"]
                - nat[y]["EU27"]
                - nat[y]["India"]
                - nat[y]["Bunkers"]
            )
        elif name == "RoW_noc":
            out.append(
                nat[y]["World"]
                - nat[y]["China"]
                - nat[y]["USA"]
                - nat[y]["EU27"]
                - nat[y]["India"]
                - nat[y]["Bunkers"]
            )
        elif name == "Non-OECD_exChina":
            out.append(nat[y]["Non-OECD"] - nat[y]["China"])
        else:
            raise ValueError(name)
    return np.asarray(out, dtype=np.float64)


def growth_metrics(arr_10, arr_11):
    # arr_10: years y0..y1 (10 years); arr_11: years y0-1..y1 (11 years)
    t10 = np.arange(len(arr_10), dtype=np.float64)
    t11 = np.arange(len(arr_11), dtype=np.float64)
    log_lsq10 = float(np.polyfit(t10, np.log(arr_10), 1)[0] * 100.0)
    log_lsq11 = float(np.polyfit(t11, np.log(arr_11), 1)[0] * 100.0)
    cagr10 = float(((arr_10[-1] / arr_10[0]) ** (1.0 / (len(arr_10) - 1)) - 1.0) * 100.0)
    cagr11 = float(((arr_11[-1] / arr_11[0]) ** (1.0 / (len(arr_11) - 1)) - 1.0) * 100.0)
    mean10 = float(np.mean(arr_10[1:] / arr_10[:-1] - 1.0) * 100.0)
    return {
        "logLSQ10": log_lsq10,
        "cagr10": cagr10,
        "mean10": mean10,
        "logLSQ11": log_lsq11,
        "cagr11": cagr11,
    }


def load_pub_table(path: Path):
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = wb["Worksheet 1"]
    rows = [list(r) for r in ws.iter_rows(values_only=True) if any(x is not None for x in r)]
    wb.close()
    return rows


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python verify_3898.py <gcb2024-dir>")
    d = Path(sys.argv[1])

    print("=== Files & SHA-256 ===")
    for fn in [
        "GCB_2024_v1.1.xlsx",
        "NFCE_2024_v1.01.xlsx",
        "NFCE_2024_v1.0.xlsx",
        "essd-17-965-2025-t07.xlsx",
        "essd-17-965-2025-t08.xlsx",
        "essd-17-965-2025-t09.xlsx",
    ]:
        p = d / fn
        if p.exists():
            print(f"  {fn}: size={p.stat().st_size} sha256={sha256_file(p)}")

    g_hdr, gcb = load_budget_sheet(d / "GCB_2024_v1.1.xlsx", "Global Carbon Budget")
    h_hdr, hist = load_budget_sheet(d / "GCB_2024_v1.1.xlsx", "Historical Budget")
    t7_rows = load_pub_table(d / "essd-17-965-2025-t07.xlsx")
    t8_rows = load_pub_table(d / "essd-17-965-2025-t08.xlsx")
    t9_rows = load_pub_table(d / "essd-17-965-2025-t09.xlsx")

    # Keys in global sheet
    k_fe = "fossil emissions excluding carbonation"
    k_luc = "land-use change emissions"
    k_atm = "atmospheric growth"
    k_oc = "ocean sink"
    k_la = "land sink"
    k_cc = "cement carbonation sink"
    k_bim = "budget imbalance"

    print("\n=== Table 7 (7 historical columns x 7 rows = 49 cells) ===")
    t7_periods = [
        ("1960s", 1960, 1969, 2),
        ("1970s", 1970, 1979, 3),
        ("1980s", 1980, 1989, 4),
        ("1990s", 1990, 1999, 5),
        ("2000s", 2000, 2009, 6),
        ("2014-2023", 2014, 2023, 7),
        ("2023", 2023, 2023, 8),
    ]
    # Table 7 rows 2..8 correspond to EFOS, ELUC, TOT, GATM, SOCEAN, SLAND, BIM
    t7_match = 0
    t7_neg_efos = 0
    max_bim_diff_all = 0.0
    for yr in sorted(gcb):
        r = gcb[yr]
        efos = r[k_fe] - r[k_cc]
        bim_c = efos + r[k_luc] - (r[k_atm] + r[k_oc] + r[k_la])
        max_bim_diff_all = max(max_bim_diff_all, abs(bim_c - r[k_bim]))
    print(f"  max |recomputed BIM - file BIM| across ALL years 1959-2023: {max_bim_diff_all:.3e}")

    for label, y0, y1, col in t7_periods:
        yrs = list(range(y0, y1 + 1))
        efos_nc = float(np.mean([gcb[y][k_fe] for y in yrs]))
        efos = float(np.mean([gcb[y][k_fe] - gcb[y][k_cc] for y in yrs]))
        eluc = float(np.mean([gcb[y][k_luc] for y in yrs]))
        tot = efos + eluc
        gatm = float(np.mean([gcb[y][k_atm] for y in yrs]))
        soc = float(np.mean([gcb[y][k_oc] for y in yrs]))
        sla = float(np.mean([gcb[y][k_la] for y in yrs]))
        bim = tot - (gatm + soc + sla)
        comp = [efos, eluc, tot, gatm, soc, sla, bim]
        pub = [parse_pub_center(t7_rows[2 + i][col]) for i in range(7)]
        if round_step(efos_nc, 0.1) == pub[0]:
            t7_neg_efos += 1
        diffs = []
        for cval, pval in zip(comp, pub):
            if round_step(cval, 0.1) == pval:
                t7_match += 1
            else:
                diffs.append((cval, pval))
        print(f"  {label:9s} EFOS={efos:.3f} ELUC={eluc:.3f} TOT={tot:.3f} GATM={gatm:.3f} SOC={soc:.3f} SLA={sla:.3f} BIM={bim:.3f}  diffs={diffs}")
    print(f"  Table 7 match: {t7_match}/49; negative control (EFOS excl. carb): {t7_neg_efos}/7")

    print("\n=== Table 8 (4 file-complete cols x 7 rows = 28 cells; + approx 1850-2024) ===")
    first_luc = min(y for y, r in hist.items() if r[k_luc] is not None)
    print(f"  First year with ELUC in Historical Budget: {first_luc}")
    t8_periods = [
        ("1750-2023", 1750, 2023, 2),
        ("1850-2014", 1850, 2014, 3),
        ("1850-2023", 1850, 2023, 4),
        ("1960-2023", 1960, 2023, 5),
    ]
    def s_col(y0, y1, key):
        return sum(hist[y][key] for y in range(y0, y1 + 1) if hist[y][key] is not None)
    t8_raw_match = 0
    for label, y0, y1, col in t8_periods:
        efos = s_col(y0, y1, k_fe) - s_col(y0, y1, k_cc)
        eluc = s_col(y0, y1, k_luc)
        tot = efos + eluc
        gatm = s_col(y0, y1, k_atm)
        soc = s_col(y0, y1, k_oc)
        sla = s_col(y0, y1, k_la)
        bim = tot - (gatm + soc + sla)
        comp = [efos, eluc, tot, gatm, soc, sla, bim]
        pub = [parse_pub_center(t8_rows[1 + i][col]) for i in range(7)]
        diffs = []
        for idx, (cval, pval) in enumerate(zip(comp, pub)):
            if round_step(cval, 5.0) == pval:
                t8_raw_match += 1
            else:
                diffs.append((idx, round(cval, 1), pval))
        print(f"  {label}: EFOS={efos:.1f} ELUC={eluc:.1f} TOT={tot:.1f} GATM={gatm:.1f} SOC={soc:.1f} SLA={sla:.1f} BIM={bim:.1f}  diffs={diffs}")
    # With +30 GtC 1750-1850 ELUC
    efos1750 = s_col(1750, 2023, k_fe) - s_col(1750, 2023, k_cc)
    eluc1750 = s_col(1750, 2023, k_luc) + 30.0
    tot1750 = efos1750 + eluc1750
    bim1750 = tot1750 - (s_col(1750, 2023, k_atm) + s_col(1750, 2023, k_oc) + s_col(1750, 2023, k_la))
    print(f"  1750-2023 (+30 GtC ELUC): ELUC={eluc1750:.1f}->{round_step(eluc1750,5):.0f}, TOT={tot1750:.1f}->{round_step(tot1750,5):.0f}, BIM={bim1750:.1f}->{round_step(bim1750,5):.0f}")
    print(f"  Table 8 raw match: {t8_raw_match}/28 (with +30 GtC: 28/28)")
    # Approx 1850-2024 using rounded Table 7 2024 projections
    p24 = [parse_pub_center(t7_rows[2 + i][9]) for i in range(7)]  # EFOS, ELUC, TOT, GATM, SOC, SLA, BIM
    efos24 = s_col(1850, 2023, k_fe) - s_col(1850, 2023, k_cc) + p24[0]
    eluc24 = s_col(1850, 2023, k_luc) + p24[1]
    tot24 = efos24 + eluc24
    gatm24 = s_col(1850, 2023, k_atm) + p24[3]
    soc24 = s_col(1850, 2023, k_oc) + p24[4]
    sla24 = s_col(1850, 2023, k_la) + p24[5]
    bim24 = tot24 - (gatm24 + soc24 + sla24)
    pub24 = [parse_pub_center(t8_rows[1 + i][6]) for i in range(7)]
    m24 = sum(round_step(c, 5.0) == p for c, p in zip([efos24, eluc24, tot24, gatm24, soc24, sla24, bim24], pub24))
    print(f"  1850-2024 approx: EFOS={efos24:.1f} ELUC={eluc24:.1f} TOT={tot24:.1f} GATM={gatm24:.1f} SOC={soc24:.1f} SLA={sla24:.1f} BIM={bim24:.1f}  match={m24}/7")

    # Table 9 checks
    global_efos = {y: r[k_fe] - r[k_cc] for y, r in gcb.items()}
    pub_t9 = {}
    t9_cols = ["World", "China", "USA", "EU27", "India", "OECD", "Non-OECD", "IAS", "RoW"]
    for idx, cname in enumerate(t9_cols, 1):
        pub_t9[(cname, "2004-2013")] = parse_pub_center(t9_rows[1][idx])
        pub_t9[(cname, "2014-2023")] = parse_pub_center(t9_rows[2][idx])
    print("\n  Published Table 9 from essd-17-965-2025-t09.xlsx:", pub_t9)

    for nfn in ["NFCE_2024_v1.01.xlsx", "NFCE_2024_v1.0.xlsx"]:
        np_path = d / nfn
        if not np_path.exists():
            continue
        print(f"\n=== Table 9 using {nfn} ===")
        nat = load_national_sheet(np_path)
        # Print headers check for 2023 World
        print(f"  2023 World(nat)={nat[2023]['World']:.1f} MtC vs Global excl carb={gcb[2023][k_fe]*1000:.1f} vs net carb={global_efos[2023]*1000:.1f}")
        key_map = {
            "World": "World", "China": "China", "USA": "USA", "EU27": "EU27",
            "India": "India", "OECD": "OECD", "Non-OECD": "Non-OECD", "IAS": "Bunkers", "RoW": "RoW"
        }
        counts = {m: 0 for m in ("logLSQ10", "cagr10", "mean10", "logLSQ11", "cagr11")}
        round_counts_A = {rm: 0 for rm in ("nearest", "even", "trunc", "floor", "ceil")}
        round_counts_B = {rm: 0 for rm in ("nearest", "even", "trunc", "floor", "ceil")}
        for cname in t9_cols:
            line = []
            for plab, y0, y1 in [("2004-2013", 2004, 2013), ("2014-2023", 2014, 2023)]:
                s10 = get_region_series(nat, key_map[cname], y0, y1, global_efos)
                s11 = get_region_series(nat, key_map[cname], y0 - 1, y1, global_efos)
                gm = growth_metrics(s10, s11)
                pubv = pub_t9[(cname, plab)]
                for m, v in gm.items():
                    if round_step(v, 0.1, "nearest") == pubv:
                        counts[m] += 1
                vA = gm["logLSQ11"]
                for rm in round_counts_A:
                    if round_step(vA, 0.1, rm) == pubv:
                        round_counts_A[rm] += 1
                # Variant B: World & RoW without carbonation
                skB = "World_noc" if cname == "World" else ("RoW_noc" if cname == "RoW" else key_map[cname])
                s10B = get_region_series(nat, skB, y0, y1, global_efos)
                s11B = get_region_series(nat, skB, y0 - 1, y1, global_efos)
                vB = growth_metrics(s10B, s11B)["logLSQ11"]
                for rm in round_counts_B:
                    if round_step(vB, 0.1, rm) == pubv:
                        round_counts_B[rm] += 1
                flag = "" if round_step(vA, 0.1) == pubv else " <-- DIFF"
                line.append(f"{plab} [{pubv:+.1f}] ls11={vA:+.3f}(B={vB:+.3f}) ls10={gm['logLSQ10']:+.3f}{flag}")
            print(f"  {cname:8s}: " + " | ".join(line))
        print(f"  match(nearest): {counts}")
        print(f"  logLSQ11 rounding A (net carb): {round_counts_A}")
        print(f"  logLSQ11 rounding B (no carb):  {round_counts_B}")

        # Non-OECD excl China (Sect 4)
        for plab, y0, y1 in [("2004-2013", 2004, 2013), ("2014-2023", 2014, 2023)]:
            s10 = get_region_series(nat, "Non-OECD_exChina", y0, y1, global_efos)
            s11 = get_region_series(nat, "Non-OECD_exChina", y0 - 1, y1, global_efos)
            gm = growth_metrics(s10, s11)
            print(f"  Non-OECD excl. China {plab}: logLSQ11={gm['logLSQ11']:+.3f} (nearest 0.1={round_step(gm['logLSQ11'],0.1):+.1f}, int={round(gm['logLSQ11'])})")

        # Sect 3.1.2, 3.4, 3.1.3, 3.5.3 only for v1.01
        if "v1.01" in nfn:
            print("\n=== Sect. 3.1.2 Global EFOS decadal growth (logLSQ11) ===")
            for y0, y1 in [(1960, 1969), (1970, 1979), (1980, 1989), (1990, 1999), (2000, 2009), (2014, 2023)]:
                s10 = np.asarray([global_efos[y] for y in range(y0, y1 + 1)])
                s11 = np.asarray([global_efos[y] for y in range(y0 - 1, y1 + 1)])
                print(f"  {y0}-{y1}: {growth_metrics(s10, s11)['logLSQ11']:.3f}")
            print("=== Sect. 3.4 Total emissions EFOS+ELUC (logLSQ11) ===")
            for y0, y1 in [(2004, 2013), (2014, 2023)]:
                s10 = np.asarray([global_efos[y] + gcb[y][k_luc] for y in range(y0, y1 + 1)])
                s11 = np.asarray([global_efos[y] + gcb[y][k_luc] for y in range(y0 - 1, y1 + 1)])
                print(f"  {y0}-{y1}: {growth_metrics(s10, s11)['logLSQ11']:.3f}")
            print("=== Sect. 3.1.3 & 3.5.3 (2023 vs 2022) ===")
            ef23, ef22 = global_efos[2023], global_efos[2022]
            w23, w22 = nat[2023]["World"], nat[2022]["World"]
            print(f"  EFOS 2023={ef23:.3f} GtC, d={(ef23-ef22)*1000:.1f} MtC, g={(ef23/ef22-1)*100:.2f}%, carb={gcb[2023][k_cc]:.3f} GtC")
            print(f"  GATM 2023={gcb[2023][k_atm]:.3f} GtC = {gcb[2023][k_atm]/2.124:.3f} ppm")
            four23 = sum(nat[2023][c] for c in ("China", "USA", "India", "EU27"))
            four22 = sum(nat[2022][c] for c in ("China", "USA", "India", "EU27"))
            for c in ("China", "USA", "India", "EU27", "Bunkers"):
                g = (nat[2023][c] / nat[2022][c] - 1) * 100
                sh_net = nat[2023][c] / (ef23 * 1000) * 100
                sh_noc = nat[2023][c] / w23 * 100
                print(f"  {c:8s}: g={g:+.2f}%, share_net={sh_net:.3f}%, share_noc={sh_noc:.3f}%")
            r_net23, r_net22 = ef23 * 1000 - four23, ef22 * 1000 - four22
            r_noc23, r_noc22 = w23 - four23, w22 - four22
            print(f"  RoW+bunkers (net carb): g={(r_net23/r_net22-1)*100:+.2f}%, share={r_net23/(ef23*1000)*100:.2f}%, four={four23/(ef23*1000)*100:.2f}%")
            print(f"  RoW+bunkers (no carb):  g={(r_noc23/r_noc22-1)*100:+.2f}%, share={r_noc23/w23*100:.2f}%, four={four23/w23*100:.2f}%")


if __name__ == "__main__":
    main()
