#!/usr/bin/env python3
"""Independent verification of paper-check/20261228-083343-gavinnull-8926.

Does NOT execute or import the author's fetch_data.sh or growth_windows.py.
Downloads the 22 ICOS Carbon Portal xlsx files (CC BY 4.0) to a scratch dir,
verifies SHA-256 prefixes, independently implements all 5 growth-rate definitions
with exact Decimal ROUND_HALF_UP rounding, and checks every edition/version table,
plus GCB 2024 p.1011 Non-OECD ex-China and GCB 2025 Table 9 publisher xlsx.
"""
from decimal import Decimal, ROUND_HALF_UP
import hashlib, json, math, os, sys, time
from pathlib import Path

import numpy as np
import openpyxl
import requests

OUT_DIR = Path(__file__).resolve().parent / "gcb_data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

OBJECTS = [
    ("3ouh1IWooae1ZhCym8El-C35", "Global_Carbon_Budget_2024_v1.1.xlsx", "de8ba1d485a8a1a7"),
    ("cRb7i0DQW5_T7hzUaDajKB4U", "Global_Carbon_Budget_2024_v1.0.xlsx", "7116fb8b40d05b9f"),
    ("XDMRHSIoybcj5UAnRE9Y62pn", "National_Fossil_Carbon_Emissions_2024v1.01.xlsx", "5c33111d2228c9b7"),
    ("mNRkixV0ZZViLvv5ADVGQCtx", "National_Fossil_Carbon_Emissions_2024v1.0.xlsx", "98d4648b15746595"),
    ("UtUDiUg-PuYWkAiHoUNn83e0", "Global_Carbon_Budget_2025_v0.3.xlsx", "52d50389483e3ee6"),
    ("oAoqlz5lCAtMBbLOfeUVrfAX", "Global_Carbon_Budget_2025_v0.7.xlsx", "a00a2a973e65080b"),
    ("qSjPBsV1drZnYdH-yCJMmkGn", "Global_Carbon_Budget_2025_v1.0.xlsx", "a928cf06c57576b6"),
    ("GCFsrGBkZ3KHniYKBJtdnRRL", "Global_Carbon_Budget_2025_v1.1.xlsx", "18216cac60646772"),
    ("g22P4olx2Ofy9nbcz9vUe5s5", "National_Fossil_Carbon_Emissions_2025_v0.1.xlsx", "836d8fe28971d8e7"),
    ("loCXyssaalv6DPdO6Qdj90qQ", "National_Fossil_Carbon_Emissions_2025_v1.0.xlsx", "968097cacb1a6a5b"),
    ("Zwr-j8cZAl6fSS1YSwrWsnlB", "Global_Carbon_Budget_2023v1.0.xlsx", "670afe8fc719025e"),
    ("NMvAsIKjrLx4KUeha_ckfVPP", "Global_Carbon_Budget_2023v1.1.xlsx", "34cbc0b082a3acbc"),
    ("_9U_AMxuaV1EtI58ZJlOguF9", "National_Fossil_Carbon_Emissions_2023v1.0.xlsx", "ffd53f00cc6e695d"),
    ("1umMtgeUlhS2Y1YW_Qp94bu3", "Global_Carbon_Budget_2022v1.0.xlsx", "d6e98cb607949614"),
    ("zL1wtJrG7Q5xdvF39Ylg3lUw", "National_Fossil_Carbon_Emissions_2022v1.0.xlsx", "ccbd70b49ac6ed0e"),
    ("axNWlHezpbMiXg1Z1VyFI9Fa", "Global_Carbon_Budget_2021v0.4.xlsx", "6b13569477b3a5b3"),
    ("0ST81nXCND5VfAQdOCSJDveT", "Global_Carbon_Budget_2021v0.6.xlsx", "d124fcd675c2343e"),
    ("Ayyw1HeihXdTUoO000dGcxrP", "Global_Carbon_Budget_2021v1.0.xlsx", "032cb0d477a28577"),
    ("rmU_viZcddCV7LdflaFGN-My", "National_Carbon_Emissions_2021v0.4.xlsx", "ae653fbe265c75d0"),
    ("lApekzcmd4DRC34oGXQqOxbJ", "National_Carbon_Emissions_2021v1.0.xlsx", "940a5e9337267780"),
    ("6QlPjfn_7uuJtAeuGGFXuPwz", "Global_Carbon_Budget_2020v1.0.xlsx", "e9094f8df9ffeeeb"),
    ("xUUehljs1oTazlGlmigAhvfe", "National_Carbon_Emissions_2020v1.0.xlsx", "c5451e8658ecd684"),
]

DEFS = ("LSQ10", "CAGR10", "MEAN10", "LSQ11", "CAGR11")
DEC_PERIODS = [(1960, 1969), (1970, 1979), (1980, 1989), (1990, 1999), (2000, 2009)]


def download_all():
    mismatches = []
    for oid, fname, expected in OBJECTS:
        dest = OUT_DIR / f"{oid}__{fname}"
        need_dl = not dest.exists() or dest.stat().st_size == 0
        if not need_dl:
            got = hashlib.sha256(dest.read_bytes()).hexdigest()[:16]
            if got != expected:
                need_dl = True
        if need_dl:
            # Fresh request per object so multiple CpLicenseAcceptedFor cookies do not collide
            r = requests.get(f"https://data.icos-cp.eu/objects/{oid}",
                             cookies={"CpLicenseAcceptedFor": oid}, timeout=60)
            r.raise_for_status()
            dest.write_bytes(r.content)
        got = hashlib.sha256(dest.read_bytes()).hexdigest()[:16]
        if got != expected:
            mismatches.append((fname, expected, got))
    print(f"ICOS_DOWNLOADED: {len(OBJECTS)}, SHA256_PREFIX_MISMATCHES: {len(mismatches)}", mismatches)


def fetch_path(fname):
    for oid, fn, _ in OBJECTS:
        if fn == fname:
            return OUT_DIR / f"{oid}__{fn}"
    raise FileNotFoundError(fname)


def load_global_xlsx(fname):
    wb = openpyxl.load_workbook(fetch_path(fname), data_only=True, read_only=True)
    ws = wb["Global Carbon Budget"]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    h = next(i for i, r in enumerate(rows) if r and r[0] == "Year")
    hdr = list(rows[h])
    i_fos = hdr.index("fossil emissions excluding carbonation")
    i_luc = hdr.index("land-use change emissions")
    i_carb = hdr.index("cement carbonation sink")
    fos, luc, carb = {}, {}, {}
    for r in rows[h + 1:]:
        if r and isinstance(r[0], (int, float)) and r[i_fos] is not None:
            y = int(r[0])
            fos[y] = float(r[i_fos])
            luc[y] = float(r[i_luc])
            carb[y] = float(r[i_carb])
    return fos, luc, carb


def load_national_xlsx(fname):
    wb = openpyxl.load_workbook(fetch_path(fname), data_only=True, read_only=True)
    ws = wb["Territorial Emissions"]
    rows = list(ws.iter_rows(values_only=True))
    wb.close()
    h = next(i for i, r in enumerate(rows) if r and r[0] is None and len(r) > 1 and r[1] == "Afghanistan")
    hdr = list(rows[h])
    targets = ("China", "USA", "India", "EU27", "OECD", "Non-OECD", "World",
               "Bunkers", "International Shipping", "International Aviation")
    cols = {name: hdr.index(name) for name in targets if name in hdr}
    out = {name: {} for name in cols}
    for r in rows[h + 1:]:
        if r and isinstance(r[0], (int, float)):
            y = int(r[0])
            for name, j in cols.items():
                if r[j] is not None:
                    out[name][y] = float(r[j])
    if "Bunkers" not in out:
        out["Bunkers"] = {y: out["International Shipping"][y] + out["International Aviation"][y]
                          for y in out["International Shipping"]}
    return out


def build_series(g_data, nat):
    fos, luc, carb = g_data
    yrs = sorted(fos)
    s = {
        "EFOS": {y: fos[y] - carb[y] for y in yrs},
        "EFOS_nc": dict(fos),
        "CARB": dict(carb),
        "TOT": {y: fos[y] - carb[y] + luc[y] for y in yrs},
        "TOT_nc": {y: fos[y] + luc[y] for y in yrs},
    }
    ny = sorted(set(nat["China"]) & set(fos))
    for k in ("China", "USA", "India", "EU27", "OECD", "Non-OECD"):
        s[k] = dict(nat[k])
    s["IAS"] = dict(nat["Bunkers"])
    s["RoW"] = {y: 1000.0 * s["EFOS"][y] - (nat["China"][y] + nat["USA"][y] + nat["India"][y] + nat["EU27"][y] + nat["Bunkers"][y]) for y in ny}
    s["RoW_nc"] = {y: nat["World"][y] - (nat["China"][y] + nat["USA"][y] + nat["India"][y] + nat["EU27"][y] + nat["Bunkers"][y]) for y in ny}
    s["NonOECD_exChina"] = {y: nat["Non-OECD"][y] - nat["China"][y] for y in ny}
    s["_wdiff"] = max(abs(nat["World"][y] - 1000.0 * fos[y]) for y in ny if y >= 1959)
    return s


def round_half_away(val: float, dec: int) -> Decimal:
    q = Decimal(1) if dec == 0 else Decimal(10) ** (-dec)
    return Decimal(f"{val:.12f}").quantize(q, rounding=ROUND_HALF_UP)


def slope(xs, ys):
    xm = sum(xs) / len(xs)
    ym = sum(ys) / len(ys)
    num = sum((x - xm) * (y - ym) for x, y in zip(xs, ys))
    den = sum((x - xm) ** 2 for x in xs)
    return num / den


def compute_defs(series, y0, y1):
    yrs10 = list(range(y0, y1 + 1))
    x10 = [series[y] for y in yrs10]
    yrs11 = list(range(y0 - 1, y1 + 1))
    x11 = [series[y] for y in yrs11]
    n = len(x10)
    return {
        "LSQ10": 100.0 * slope(yrs10, [math.log(v) for v in x10]),
        "CAGR10": 100.0 * ((x10[-1] / x10[0]) ** (1.0 / (n - 1)) - 1.0),
        "MEAN10": 100.0 * (sum(x10[i + 1] / x10[i] - 1.0 for i in range(n - 1)) / (n - 1)),
        "LSQ11": 100.0 * slope(yrs11, [math.log(v) for v in x11]),
        "CAGR11": 100.0 * ((x11[-1] / x11[0]) ** (1.0 / n) - 1.0),
    }


def leap_adjust(series):
    def is_leap(y):
        return y % 4 == 0 and (y % 100 != 0 or y % 400 == 0)
    return {y: v * 365.0 / (366.0 if is_leap(y) else 365.0) for y, v in series.items()}


def abs_trends(series, y0, y1):
    yrs10 = list(range(y0, y1 + 1))
    x10 = [series[y] / 1000.0 for y in yrs10]
    yrs11 = list(range(y0 - 1, y1 + 1))
    x11 = [series[y] / 1000.0 for y in yrs11]
    d = (x10[-1] - x10[0]) / (len(x10) - 1)
    return {
        "LSQ10": slope(yrs10, x10),
        "CAGR10": d,
        "MEAN10": d,
        "LSQ11": slope(yrs11, x11),
        "CAGR11": (x11[-1] - x11[0]) / len(x10),
    }


def score_cells(s, cells, repl=None, leap=False):
    repl = repl or {}
    counts = {d: 0 for d in DEFS}
    dist = 0
    mismatches = {d: [] for d in DEFS}
    for name, (y0, y1), pub, dec in cells:
        k = repl.get(name, name)
        ser = leap_adjust(s[k]) if leap else s[k]
        vals = compute_defs(ser, y0, y1)
        rvals = {d: round_half_away(vals[d], dec) for d in DEFS}
        pub_d = round_half_away(pub, dec)
        if len(set(rvals.values())) > 1:
            dist += 1
        for d in DEFS:
            if rvals[d] == pub_d:
                counts[d] += 1
            else:
                mismatches[d].append(f"{k} {y0}-{y1} ({vals[d]:+.3f} vs {pub:+.{dec}f})")
    return counts, dist, mismatches


def check_gcb2025_t09():
    url = "https://essd.copernicus.org/articles/18/3211/2026/essd-18-3211-2026-t09.xlsx"
    try:
        r = requests.get(url, timeout=30)
        print(f"\nPUBLISHER_T09_2025: status={r.status_code} len={len(r.content)}")
        if r.status_code == 200:
            p = OUT_DIR / "essd-18-3211-2026-t09.xlsx"
            p.write_bytes(r.content)
            wb = openpyxl.load_workbook(p, data_only=True)
            for sn in wb.sheetnames:
                ws = wb[sn]
                print(f"  SHEET {sn}:")
                for row in ws.iter_rows(values_only=True):
                    if any(x is not None for x in row):
                        print("   ", list(row))
            wb.close()
    except Exception as e:
        print(f"\nPUBLISHER_T09_2025: ERROR {e}")


def main():
    t0 = time.time()
    download_all()
    check_gcb2025_t09()

    NC = {"EFOS": "EFOS_nc", "RoW": "RoW_nc", "TOT": "TOT_nc"}
    HYB = {"RoW": "RoW_nc"}

    def decs(vals):
        return [("EFOS", p, v, 1) for p, v in zip(DEC_PERIODS, vals)]

    EDITIONS = {
        "GCB2024": decs([4.3, 3.2, 1.6, 1.0, 2.8]) + [("TOT", (2004, 2013), 2.0, 1)] + [
            (s, p, v, 1) for s, vv in (
                ("EFOS", (2.4, 0.6)), ("China", (7.5, 1.9)), ("USA", (-1.4, -1.2)),
                ("EU27", (-1.8, -2.1)), ("India", (6.4, 3.6)), ("OECD", (-0.9, -1.4)),
                ("Non-OECD", (4.9, 1.8)), ("IAS", (2.6, -1.6)), ("RoW", (1.9, 0.4)))
            for p, v in zip(((2004, 2013), (2014, 2023)), vv)
        ],
        "GCB2025": decs([4.3, 3.1, 1.5, 1.0, 2.8]) + [
            ("EFOS", (2010, 2019), 1.2, 1), ("TOT", (2015, 2024), 0.3, 1),
            ("TOT", (2005, 2014), 1.9, 1), ("EFOS", (2005, 2014), 2.2, 1),
            ("OECD", (2005, 2014), -0.9, 1),
        ] + [
            (s, p, v, 1) for s, vv in (
                ("EFOS", (2.1, 0.8)), ("China", (6.7, 2.5)), ("USA", (-1.4, -1.2)),
                ("India", (6.4, 3.6)), ("EU27", (2.2, -2.5)), ("OECD", (-1.0, -1.5)),
                ("Non-OECD", (4.6, 2.1)), ("IAS", (1.9, -1.4)), ("RoW", (1.8, 0.6)))
            for p, v in zip(((2005, 2014), (2015, 2024)), vv)
        ],
        "GCB2023": decs([4.3, 3.2, 1.6, 1.0, 2.8]) + [
            ("EFOS", (2013, 2022), 0.5, 1), ("China", (2013, 2022), 1.6, 1),
            ("India", (2013, 2022), 3.5, 1), ("EU27", (2013, 2022), -1.7, 1),
            ("USA", (2013, 2022), -1.0, 1), ("NonOECD_exChina", (2000, 2009), 3.1, 1),
            ("NonOECD_exChina", (2013, 2022), 1.5, 1), ("China", (2000, 2009), 9, 0),
        ],
        "GCB2022": decs([4.3, 3.2, 1.6, 0.9, 3.0]) + [
            ("EFOS", (2012, 2021), 0.5, 1), ("China", (2012, 2021), 1.5, 1),
            ("India", (2012, 2021), 3.8, 1), ("EU27", (2012, 2021), -1.8, 1),
            ("USA", (2012, 2021), -1.1, 1), ("NonOECD_exChina", (2000, 2009), 3.3, 1),
            ("NonOECD_exChina", (2012, 2021), 1.6, 1), ("EFOS", (2000, 2009), 3, 0),
        ],
        "GCB2021": decs([4.3, 3.2, 1.6, 0.9, 3.0]) + [
            ("EFOS", (2011, 2020), 0.6, 1), ("China", (2011, 2020), 1.0, 1),
            ("India", (2011, 2020), 3.9, 1), ("EU27", (2011, 2020), -1.9, 1),
            ("USA", (2011, 2020), -1.1, 1), ("NonOECD_exChina", (2000, 2009), 3, 0),
            ("EFOS", (2000, 2009), 3, 0),
        ],
        "GCB2020": decs([4.3, 3.1, 1.6, 0.9, 3.0]) + [
            ("EFOS", (2010, 2019), 1.2, 1), ("China", (2010, 2019), 1.2, 1),
            ("India", (2010, 2019), 5.1, 1), ("EU27", (2010, 2019), -1.4, 1),
            ("USA", (2010, 2019), -0.7, 1),
            ("CARB", (1960, 1969), 6.7, 1), ("CARB", (1980, 1989), 3.3, 1),
            ("CARB", (2000, 2009), 6.2, 1), ("CARB", (2010, 2019), 3.5, 1),
        ],
    }

    RUNS = {
        "GCB2024": [("v1.1/v1.01", "Global_Carbon_Budget_2024_v1.1.xlsx", "National_Fossil_Carbon_Emissions_2024v1.01.xlsx"),
                    ("v1.0/v1.0", "Global_Carbon_Budget_2024_v1.0.xlsx", "National_Fossil_Carbon_Emissions_2024v1.0.xlsx")],
        "GCB2025": [("v1.0/v1.0", "Global_Carbon_Budget_2025_v1.0.xlsx", "National_Fossil_Carbon_Emissions_2025_v1.0.xlsx"),
                    ("v0.7/v0.1", "Global_Carbon_Budget_2025_v0.7.xlsx", "National_Fossil_Carbon_Emissions_2025_v0.1.xlsx"),
                    ("v0.3/v0.1", "Global_Carbon_Budget_2025_v0.3.xlsx", "National_Fossil_Carbon_Emissions_2025_v0.1.xlsx"),
                    ("v1.1/v1.0", "Global_Carbon_Budget_2025_v1.1.xlsx", "National_Fossil_Carbon_Emissions_2025_v1.0.xlsx")],
        "GCB2023": [("v1.0/v1.0", "Global_Carbon_Budget_2023v1.0.xlsx", "National_Fossil_Carbon_Emissions_2023v1.0.xlsx"),
                    ("v1.1/v1.0", "Global_Carbon_Budget_2023v1.1.xlsx", "National_Fossil_Carbon_Emissions_2023v1.0.xlsx")],
        "GCB2022": [("v1.0/v1.0", "Global_Carbon_Budget_2022v1.0.xlsx", "National_Fossil_Carbon_Emissions_2022v1.0.xlsx")],
        "GCB2021": [("v1.0/v1.0", "Global_Carbon_Budget_2021v1.0.xlsx", "National_Carbon_Emissions_2021v1.0.xlsx"),
                    ("v0.6/v0.4", "Global_Carbon_Budget_2021v0.6.xlsx", "National_Carbon_Emissions_2021v0.4.xlsx"),
                    ("v0.4/v0.4", "Global_Carbon_Budget_2021v0.4.xlsx", "National_Carbon_Emissions_2021v0.4.xlsx")],
        "GCB2020": [("v1.0/v1.0", "Global_Carbon_Budget_2020v1.0.xlsx", "National_Carbon_Emissions_2020v1.0.xlsx")],
    }

    gcache, ncache = {}, {}
    for ed, runs in RUNS.items():
        cells = EDITIONS[ed]
        print(f"\n=== {ed} ({len(cells)} cells) ===")
        for idx, (lbl, gf, nf) in enumerate(runs):
            g = gcache.setdefault(gf, load_global_xlsx(gf))
            nat = ncache.setdefault(nf, load_national_xlsx(nf))
            s = build_series(g, nat)
            c1, d1, m1 = score_cells(s, cells)
            c2, d2, m2 = score_cells(s, cells, repl=NC)
            c3, d3, _ = score_cells(s, cells, leap=True)
            print(f"  [{lbl}] incl={c1} dist={d1} | nocarb={c2} dist={d2} | leap={c3}")
            if idx == 0:
                print(f"    LSQ11_miss_incl={m1['LSQ11']}")
                if any(x[0] == "RoW" for x in cells):
                    ch, dh, mh = score_cells(s, cells, repl=HYB)
                    print(f"    hybrid_RoW_nocarb={ch} LSQ11_miss={mh['LSQ11']}")
                # Global vs national subsets
                gl = [x for x in cells if x[0] in ("EFOS", "TOT", "CARB")]
                na = [x for x in cells if x[0] not in ("EFOS", "TOT", "CARB")]
                cg, _, _ = score_cells(s, gl); cgn, _, _ = score_cells(s, gl, repl=NC)
                cn, _, _ = score_cells(s, na); cnn, _, _ = score_cells(s, na, repl=NC)
                print(f"    global_incl={cg} global_nc={cgn} | nat_incl={cn} nat_nc={cnn}")
                if ed == "GCB2024":
                    for p in ((2004, 2013), (2014, 2023)):
                        r = compute_defs(s["NonOECD_exChina"], p[0], p[1])
                        print(f"    GCB2024_p1011_NonOECD_exChina {p[0]}-{p[1]}: " + " ".join(f"{k}={v:.3f}" for k, v in r.items()))
                if ed == "GCB2023":
                    r_no = compute_defs(s["Non-OECD"], 2000, 2009)
                    print("    GCB2023_NonOECD_2000-2009_qual:", {k: round(v, 2) for k, v in r_no.items()})
                if ed == "GCB2022":
                    r_ne = compute_defs(s["NonOECD_exChina"], 2000, 2009)
                    r_ne2 = compute_defs(s["NonOECD_exChina"], 2012, 2021)
                    print("    GCB2022_NonOECD_exChina_2000s:", {k: round(v, 3) for k, v in r_ne.items()})
                    print("    GCB2022_NonOECD_exChina_2012-2021:", {k: round(v, 3) for k, v in r_ne2.items()})
                if ed == "GCB2020":
                    fos_only = [x for x in cells if x[0] != "CARB"]
                    carb_only = [x for x in cells if x[0] == "CARB"]
                    cf, _, _ = score_cells(s, fos_only); cfn, _, _ = score_cells(s, fos_only, repl=NC)
                    cc, _, _ = score_cells(s, carb_only)
                    print(f"    GCB2020_FOS10_incl={cf} FOS10_nc={cfn} CARB4={cc}")
                    print("    GCB2020_ABS_TRENDS:")
                    for nm, pub, dec in (("China", 0.046, 3), ("India", 0.025, 3), ("EU27", -0.014, 3), ("USA", -0.01, 2)):
                        ar = abs_trends(s[nm], 2010, 2019)
                        print(f"      {nm}: pub={pub} " + " ".join(f"{k}={v:+.4f}" for k, v in ar.items()))
                    print("    GCB2020_COUNTRIES_2010-2019:")
                    for nm in ("China", "India", "EU27", "USA"):
                        rr = compute_defs(s[nm], 2010, 2019)
                        print(f"      {nm}: " + " ".join(f"{k}={v:+.3f}" for k, v in rr.items()))
                if ed == "GCB2025":
                    for label, ser, y0, y1 in (
                        ("EFOS_incl 2005-2014", s["EFOS"], 2005, 2014),
                        ("EFOS_nc 2005-2014", s["EFOS_nc"], 2005, 2014),
                        ("EFOS_incl 2015-2024", s["EFOS"], 2015, 2024),
                        ("OECD 2005-2014", s["OECD"], 2005, 2014),
                        ("EU27 2005-2014", s["EU27"], 2005, 2014),
                        ("RoW_incl 2005-2014", s["RoW"], 2005, 2014),
                        ("RoW_nc 2005-2014", s["RoW_nc"], 2005, 2014),
                        ("RoW_incl 2015-2024", s["RoW"], 2015, 2024),
                        ("RoW_nc 2015-2024", s["RoW_nc"], 2015, 2024),
                        ("China 2005-2014", s["China"], 2005, 2014),
                        ("IAS 2015-2024", s["IAS"], 2015, 2024),
                        ("Non-OECD 2005-2014", s["Non-OECD"], 2005, 2014),
                    ):
                        rr = compute_defs(ser, y0, y1)
                        print(f"    GCB2025 {label}: " + " ".join(f"{k}={v:+.3f}" for k, v in rr.items()))
    print(f"\nTOTAL_TIME: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8")
    main()
