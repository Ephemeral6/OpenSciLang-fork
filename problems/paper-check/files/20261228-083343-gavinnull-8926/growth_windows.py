"""Which window do Global Carbon Budget (GCB) papers use for multi-year fossil CO2 growth rates?

Compares five candidate definitions with every multi-year growth rate printed in GCB 2020, 2021,
2022, 2023 and 2025 that can be recomputed from the public data, plus GCB 2024 as a positive control.
Data: ICOS Carbon Portal, doi:10.18160/GCP-2020 ... GCP-2025 (CC BY 4.0). Files are looked up by
their original ICOS file names (a prefix such as "<ICOS id>__" is allowed) in DATA_DIR.

Usage: python growth_windows.py DATA_DIR        (Python >= 3.8, numpy, openpyxl)
"""
import glob
import math
import os
import sys

import numpy as np
import openpyxl

DATA = sys.argv[1]

# ---------------------------------------------------------------- candidate definitions
# period = (y0, y1), inclusive; n = y1 - y0 + 1 (10 for a decade). "pre" = the year y0 - 1.
DEFS = ("LSQ10", "CAGR10", "MEAN10", "LSQ11", "CAGR11")


def ols_slope(t, y):
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    tc = t - t.mean()
    return float((tc * (y - y.mean())).sum() / (tc * tc).sum())


def rates(series, y0, y1):
    """series: dict year -> value. Returns % per year under each definition."""
    yrs = list(range(y0, y1 + 1))
    x = np.array([series[y] for y in yrs], float)
    xp = np.array([series[y] for y in range(y0 - 1, y1 + 1)], float)
    n = len(x)
    return {
        "LSQ10": 100 * ols_slope(yrs, np.log(x)),                       # ln-linear fit, period only
        "CAGR10": 100 * ((x[-1] / x[0]) ** (1 / (n - 1)) - 1),          # first-to-last year of period
        "MEAN10": 100 * float(np.mean(x[1:] / x[:-1] - 1)),             # mean of n-1 annual changes
        "LSQ11": 100 * ols_slope(range(y0 - 1, y1 + 1), np.log(xp)),     # ln-linear fit incl. pre year
        "CAGR11": 100 * ((xp[-1] / xp[0]) ** (1 / n) - 1),              # n steps from pre year
    }


def abs_rates(series, y0, y1):
    """Absolute trends (same units as series per year), for the GtC/yr numbers in GCB 2020."""
    yrs = list(range(y0, y1 + 1))
    x = np.array([series[y] for y in yrs], float)
    xp = np.array([series[y] for y in range(y0 - 1, y1 + 1)], float)
    d = (x[-1] - x[0]) / (len(x) - 1)
    return {"LSQ10": ols_slope(yrs, x), "CAGR10": d, "MEAN10": d,
            "LSQ11": ols_slope(range(y0 - 1, y1 + 1), xp), "CAGR11": (xp[-1] - xp[0]) / len(x)}


def rnd(v, dec):
    """Round half away from zero to `dec` decimals (the printed precision)."""
    f = 10 ** dec
    return math.copysign(math.floor(abs(v) * f + 0.5 + 1e-12) / f, v)


# ---------------------------------------------------------------- data loading
def find(fname):
    hits = glob.glob(os.path.join(DATA, "*" + fname))
    if len(hits) != 1:
        sys.exit(f"cannot find exactly one file matching *{fname} in {DATA}: {hits}")
    return hits[0]


def load_global(fname):
    rows = list(openpyxl.load_workbook(find(fname), data_only=True, read_only=True)
                ["Global Carbon Budget"].iter_rows(values_only=True))
    h = next(i for i, r in enumerate(rows) if r and r[0] == "Year")
    cols = list(rows[h])
    c = {k: cols.index(k) for k in ("fossil emissions excluding carbonation", "land-use change emissions",
                                    "cement carbonation sink")}
    out = {"FOS": {}, "LUC": {}, "CARB": {}}
    for r in rows[h + 1:]:
        if r and isinstance(r[0], (int, float)) and r[c["fossil emissions excluding carbonation"]] is not None:
            y = int(r[0])
            out["FOS"][y] = float(r[c["fossil emissions excluding carbonation"]])
            out["LUC"][y] = float(r[c["land-use change emissions"]])
            out["CARB"][y] = float(r[c["cement carbonation sink"]])
    return out


def load_national(fname):
    rows = list(openpyxl.load_workbook(find(fname), data_only=True, read_only=True)
                ["Territorial Emissions"].iter_rows(values_only=True))
    h = next(i for i, r in enumerate(rows) if r and r[0] is None and len(r) > 1 and r[1] == "Afghanistan")
    names = list(rows[h])
    want = ("China", "USA", "India", "EU27", "OECD", "Non-OECD", "World", "Bunkers",
            "International Shipping", "International Aviation")
    col = {n: names.index(n) for n in want if n in names}
    out = {n: {} for n in col}
    for r in rows[h + 1:]:
        if r and isinstance(r[0], (int, float)):
            for n, j in col.items():
                if r[j] is not None:
                    out[n][int(r[0])] = float(r[j])
    if "Bunkers" not in out:  # GCB 2025 files split international transport into two columns
        out["Bunkers"] = {y: out["International Shipping"][y] + out["International Aviation"][y]
                          for y in out["International Shipping"]}
    return out


def build(g, nat):
    """Series used by the papers. Global sheet in GtC, national sheet in MtC."""
    yrs = sorted(g["FOS"])
    S = {
        "EFOS": {y: g["FOS"][y] - g["CARB"][y] for y in yrs},       # incl. cement carbonation sink
        "EFOS_nocarb": dict(g["FOS"]),                               # fossil excl. carbonation sink
        "CARB": dict(g["CARB"]),                                     # carbonation sink (positive)
        "TOT": {y: g["FOS"][y] - g["CARB"][y] + g["LUC"][y] for y in yrs},
        "TOT_nocarb": {y: g["FOS"][y] + g["LUC"][y] for y in yrs},
    }
    if nat:
        ny = sorted(set(nat["China"]) & set(g["FOS"]))
        for k in ("China", "USA", "India", "EU27", "OECD", "Non-OECD"):
            S[k] = dict(nat[k])
        S["IAS"] = dict(nat["Bunkers"])
        four = lambda y: nat["China"][y] + nat["USA"][y] + nat["India"][y] + nat["EU27"][y] + nat["Bunkers"][y]
        S["RoW"] = {y: 1000 * S["EFOS"][y] - four(y) for y in ny}             # World incl. carbonation
        S["RoW_nocarb"] = {y: nat["World"][y] - four(y) for y in ny}          # national-file World
        S["NonOECD_exChina"] = {y: nat["Non-OECD"][y] - nat["China"][y] for y in ny}
        S["_worlddiff"] = max(abs(nat["World"][y] - 1000 * g["FOS"][y]) for y in ny if y >= 1959)
    return S


# ---------------------------------------------------------------- published values
# (series, (y0, y1), printed value, decimals, locator, note). decimals=0 marks integer-precision text.
# Qualitative bounds ("more than 6 %", "nearly 10 %", ...) are listed in QUAL and not scored.
DEC = [(1960, 1969), (1970, 1979), (1980, 1989), (1990, 1999), (2000, 2009)]


def decades(vals, loc, extra):
    return [("EFOS", p, v, 1, loc, "") for p, v in zip(DEC, vals)] + extra


CELLS = {
    # text values that repeat a Table 9 cell are counted once, under Table 9
    "GCB2024": decades([4.3, 3.2, 1.6, 1.0, 2.8], "S3.1.2 p.985", [
        ("TOT", (2004, 2013), 2.0, 1, "S3.4 p.994", ""),
    ]) + [(s, p, v, 1, "Table 9 p.1012", lab) for lab, s, vv in (
        ("World", "EFOS", (2.4, 0.6)), ("China", "China", (7.5, 1.9)), ("USA", "USA", (-1.4, -1.2)),
        ("EU27", "EU27", (-1.8, -2.1)), ("India", "India", (6.4, 3.6)), ("OECD", "OECD", (-0.9, -1.4)),
        ("Non-OECD", "Non-OECD", (4.9, 1.8)), ("IAS", "IAS", (2.6, -1.6)), ("RoW", "RoW", (1.9, 0.4)))
        for p, v in zip(((2004, 2013), (2014, 2023)), vv)],
    "GCB2025": decades([4.3, 3.1, 1.5, 1.0, 2.8], "S3.1.2 pp.3232-3233", [
        ("EFOS", (2010, 2019), 1.2, 1, "S3.1.2 p.3233", "2010s"),
        ("TOT", (2015, 2024), 0.3, 1, "Exec. summary p.3215; S3.4 p.3240", ""),
        ("TOT", (2005, 2014), 1.9, 1, "Exec. summary p.3215; S3.4 p.3240", ""),
        ("EFOS", (2005, 2014), 2.2, 1, "S4 p.3258 (Kaya paragraph)", "Table 9 prints 2.1"),
        ("OECD", (2005, 2014), -0.9, 1, "S4 p.3258", "Table 9 prints -1.0"),
    ]) + [(s, p, v, 1, "Table 9 p.3259", lab) for lab, s, vv in (
        ("World", "EFOS", (2.1, 0.8)), ("China", "China", (6.7, 2.5)), ("USA", "USA", (-1.4, -1.2)),
        ("India", "India", (6.4, 3.6)), ("EU27", "EU27", (2.2, -2.5)), ("OECD", "OECD", (-1.0, -1.5)),
        ("Non-OECD", "Non-OECD", (4.6, 2.1)), ("IAS", "IAS", (1.9, -1.4)), ("RoW", "RoW", (1.8, 0.6)))
        for p, v in zip(((2005, 2014), (2015, 2024)), vv)],
    "GCB2023": decades([4.3, 3.2, 1.6, 1.0, 2.8], "S3.1.2 p.5319", [
        ("EFOS", (2013, 2022), 0.5, 1, "S3.1.2 p.5319 (also S4 p.5344)", ""),
        ("China", (2013, 2022), 1.6, 1, "S3.1.2 p.5319 (also S4 p.5344)", ""),
        ("India", (2013, 2022), 3.5, 1, "S3.1.2 p.5319", ""),
        ("EU27", (2013, 2022), -1.7, 1, "S3.1.2 p.5319", ""),
        ("USA", (2013, 2022), -1.0, 1, "S3.1.2 p.5320", ""),
        ("NonOECD_exChina", (2000, 2009), 3.1, 1, "S4 p.5344", "'2000s' read as 2000-2009"),
        ("NonOECD_exChina", (2013, 2022), 1.5, 1, "S4 p.5344", ""),
        ("China", (2000, 2009), 9, 0, "S4 p.5344", "integer; '2000s' read as 2000-2009"),
    ]),
    "GCB2022": decades([4.3, 3.2, 1.6, 0.9, 3.0], "S3.1.2 p.4826", [
        ("EFOS", (2012, 2021), 0.5, 1, "S3.1.2 p.4826 (also S4 p.4847)", ""),
        ("China", (2012, 2021), 1.5, 1, "S3.1.2 p.4826 (also S4 p.4847)", ""),
        ("India", (2012, 2021), 3.8, 1, "S3.1.2 p.4826", ""),
        ("EU27", (2012, 2021), -1.8, 1, "S3.1.2 p.4826", ""),
        ("USA", (2012, 2021), -1.1, 1, "S3.1.2 p.4826", ""),
        ("NonOECD_exChina", (2000, 2009), 3.3, 1, "S4 p.4847", "'2000s' read as 2000-2009"),
        ("NonOECD_exChina", (2012, 2021), 1.6, 1, "S4 p.4847", ""),
        ("EFOS", (2000, 2009), 3, 0, "S4 p.4847", "integer ('+3 %')"),
    ]),
    "GCB2021": decades([4.3, 3.2, 1.6, 0.9, 3.0], "S3.1.2 p.1932", [
        ("EFOS", (2011, 2020), 0.6, 1, "S3.1.2 p.1932", ""),
        ("China", (2011, 2020), 1.0, 1, "S3.1.2 p.1932", ""),
        ("India", (2011, 2020), 3.9, 1, "S3.1.2 p.1932", ""),
        ("EU27", (2011, 2020), -1.9, 1, "S3.1.2 p.1932", ""),
        ("USA", (2011, 2020), -1.1, 1, "S3.1.2 p.1932", ""),
        ("NonOECD_exChina", (2000, 2009), 3, 0, "S4 p.1951", "integer"),
        ("EFOS", (2000, 2009), 3, 0, "S4 p.1950", "integer ('+3 %')"),
    ]),
    "GCB2020": decades([4.3, 3.1, 1.6, 0.9, 3.0], "S3.1.1 p.3291", [
        ("EFOS", (2010, 2019), 1.2, 1, "S3.1.1 p.3291; S3.2.1 p.3296", "carbonation incl."),
        ("China", (2010, 2019), 1.2, 1, "S3.2.1 p.3296", ""),
        ("India", (2010, 2019), 5.1, 1, "S3.2.1 p.3296", ""),
        ("EU27", (2010, 2019), -1.4, 1, "S3.2.1 p.3296", ""),
        ("USA", (2010, 2019), -0.7, 1, "S3.2.1 p.3296", ""),
        ("CARB", (1960, 1969), 6.7, 1, "S3.1.1 p.3292", "carbonation sink"),
        ("CARB", (1980, 1989), 3.3, 1, "S3.1.1 p.3292", "carbonation sink"),
        ("CARB", (2000, 2009), 6.2, 1, "S3.1.1 p.3292", "carbonation sink"),
        ("CARB", (2010, 2019), 3.5, 1, "S3.1.1 p.3292", "carbonation sink"),
    ]),
}
# GCB 2020 S3.2.1 p.3296 absolute 10-year trends in GtC/yr per year (national file is MtC)
ABS2020 = [("China", 0.046, 3), ("India", 0.025, 3), ("EU27", -0.014, 3), ("USA", -0.01, 2)]
QUAL = {
    "GCB2023": [("Non-OECD", (2000, 2009), "more than 6 %"), ("Non-OECD", (2013, 2022), "less than 2 %")],
    "GCB2022": [("Non-OECD", (2000, 2009), "almost 6 %"), ("Non-OECD", (2012, 2021), "less than 2 %"),
                ("China", (2000, 2009), "nearly 10 %")],
    # GCB 2021 S4 gives the global rate for 2012-2021 incl. the projected 2021, so its "last decade"
    # (China "2 %", non-OECD excl. China "2 %") may include a year that is not in the data files.
    "GCB2021": [("Non-OECD", (2000, 2009), "over 5 %"), ("Non-OECD", (2011, 2020), "around 2 % (period unclear)"),
                ("China", (2000, 2009), "nearly 10 %"), ("China", (2011, 2020), "2 % (period unclear)"),
                ("NonOECD_exChina", (2011, 2020), "2 % (period unclear)")],
    "GCB2025": [("EFOS", (2000, 2009), "nearly +3 %")],
}

RUNS = {  # (label, global file, national file); the first combination is the primary one
    "GCB2024": [("G v1.1 + N v1.01", "Global_Carbon_Budget_2024_v1.1.xlsx", "National_Fossil_Carbon_Emissions_2024v1.01.xlsx"),
                ("G v1.0 + N v1.0", "Global_Carbon_Budget_2024_v1.0.xlsx", "National_Fossil_Carbon_Emissions_2024v1.0.xlsx")],
    "GCB2025": [("G v1.0 + N v1.0", "Global_Carbon_Budget_2025_v1.0.xlsx", "National_Fossil_Carbon_Emissions_2025_v1.0.xlsx"),
                ("G v0.7 + N v0.1", "Global_Carbon_Budget_2025_v0.7.xlsx", "National_Fossil_Carbon_Emissions_2025_v0.1.xlsx"),
                ("G v0.3 + N v0.1", "Global_Carbon_Budget_2025_v0.3.xlsx", "National_Fossil_Carbon_Emissions_2025_v0.1.xlsx"),
                ("G v1.1 + N v1.0", "Global_Carbon_Budget_2025_v1.1.xlsx", "National_Fossil_Carbon_Emissions_2025_v1.0.xlsx")],
    "GCB2023": [("G v1.0 + N v1.0", "Global_Carbon_Budget_2023v1.0.xlsx", "National_Fossil_Carbon_Emissions_2023v1.0.xlsx"),
                ("G v1.1 + N v1.0", "Global_Carbon_Budget_2023v1.1.xlsx", "National_Fossil_Carbon_Emissions_2023v1.0.xlsx")],
    "GCB2022": [("G v1.0 + N v1.0", "Global_Carbon_Budget_2022v1.0.xlsx", "National_Fossil_Carbon_Emissions_2022v1.0.xlsx")],
    "GCB2021": [("G v1.0 + N v1.0", "Global_Carbon_Budget_2021v1.0.xlsx", "National_Carbon_Emissions_2021v1.0.xlsx"),
                ("G v0.6 + N v0.4", "Global_Carbon_Budget_2021v0.6.xlsx", "National_Carbon_Emissions_2021v0.4.xlsx"),
                ("G v0.4 + N v0.4", "Global_Carbon_Budget_2021v0.4.xlsx", "National_Carbon_Emissions_2021v0.4.xlsx")],
    "GCB2020": [("G v1.0 + N v1.0", "Global_Carbon_Budget_2020v1.0.xlsx", "National_Carbon_Emissions_2020v1.0.xlsx")],
}

NOCARB = {"EFOS": "EFOS_nocarb", "RoW": "RoW_nocarb", "TOT": "TOT_nocarb"}


def leapadj(s):
    return {y: v * 365.0 / (366 if (y % 4 == 0 and (y % 100 != 0 or y % 400 == 0)) else 365) for y, v in s.items()}


GLOBAL = ("EFOS", "TOT", "CARB")  # series from the global file; the rest use the national file


def score(S, cells, sub=None, leap=False, verbose=False):
    """sub: optional {series: replacement series}, e.g. NOCARB."""
    sub = sub or {}
    tot = {d: 0 for d in DEFS}
    miss = {d: [] for d in DEFS}
    ndist = 0
    uniq = {d: 0 for d in DEFS}
    for s, (y0, y1), pub, dec, loc, note in cells:
        key = sub.get(s, s)
        ser = leapadj(S[key]) if leap else S[key]
        r = rates(ser, y0, y1)
        rr = {d: rnd(r[d], dec) for d in DEFS}
        ok = {d: abs(rr[d] - pub) < 1e-9 for d in DEFS}
        dist = len(set(rr.values())) > 1
        ndist += dist
        for d in DEFS:
            tot[d] += ok[d]
            if not ok[d]:
                miss[d].append(f"{key} {y0}-{y1}")
            if ok[d] and sum(ok.values()) == 1:
                uniq[d] += 1
        if verbose:
            fr = abs(r["LSQ11"]) * 10 ** dec
            near = abs(fr - math.floor(fr) - 0.5) / 10 ** dec  # distance of LSQ11 from a rounding boundary
            print(f"  {key:16s} {y0}-{y1} pub {pub:+.{dec}f} | " +
                  " ".join(f"{d}={r[d]:+.3f}{'*' if ok[d] else ' '}" for d in DEFS) +
                  f" |{' dist' if dist else ' same'}{' nearLSQ11' if near < 0.003 else ''} | {loc}{' ; ' + note if note else ''}")
    return tot, miss, ndist, uniq


def summary(lab, n, tot, ndist, uniq):
    print(f"  {lab}: " + ", ".join(f"{d} {tot[d]}/{n}" for d in DEFS) +
          f" | cells where definitions differ after rounding: {ndist}/{n} | matched by one definition only: " +
          ", ".join(f"{d} {uniq[d]}" for d in DEFS if uniq[d]))


cache = {}
for ed, runs in RUNS.items():
    cells = CELLS[ed]
    print(f"\n==================== {ed}: {len(cells)} scored cells "
          f"({sum(1 for c in cells if c[3] == 0)} of them integer precision) ====================")
    for i, (lab, gf, nf) in enumerate(runs):
        g = cache.setdefault(gf, load_global(gf))
        nat = cache.setdefault(nf, load_national(nf))
        S = build(g, nat)
        print(f"-- data {lab}: {gf} | {nf} | max|national World - global fossil excl. carb.| = "
              f"{S['_worlddiff']:.3f} MtC (1959+)")
        if i == 0:
            print("  per cell (value of each definition; * = equals the printed value after rounding):")
        tot, miss, ndist, uniq = score(S, cells, verbose=(i == 0))
        summary("carbonation as printed (World/RoW/total incl. carbonation sink)", len(cells), tot, ndist, uniq)
        for d in DEFS:
            if miss[d] and d in ("LSQ11", "LSQ10"):
                print(f"    {d} mismatches: {miss[d]}")
        nc = [c for c in cells if c[0] in NOCARB]
        if i == 0 and nc:
            print("  cells that depend on the carbonation sink, recomputed WITHOUT it:")
            score(S, nc, sub=NOCARB, verbose=True)
        tot2, miss2, nd2, u2 = score(S, cells, sub=NOCARB)
        summary("World/RoW/total WITHOUT carbonation sink", len(cells), tot2, nd2, u2)
        print(f"    LSQ11 mismatches: {miss2['LSQ11']}")
        if any(c[0] == "RoW" for c in cells):
            t5, m5, nd5, u5 = score(S, cells, sub={"RoW": "RoW_nocarb"})
            summary("World/total incl. carbonation sink, RoW from World WITHOUT it", len(cells), t5, nd5, u5)
            print(f"    LSQ11 mismatches: {m5['LSQ11']}")
        tot3, miss3, nd3, u3 = score(S, cells, leap=True)
        summary("leap-year adjusted annual values (x365/366 in leap years), carbonation as printed",
                len(cells), tot3, nd3, u3)
        for gl, sel in ((("global-file series (EFOS/TOT/CARB)", lambda c: c[0] in GLOBAL),
                         ("national-file series", lambda c: c[0] not in GLOBAL)) if i == 0 else ()):
            sc = [c for c in cells if sel(c)]
            for vl, sub in (("as printed", {}), ("no carbonation", NOCARB)):
                t, _, nd, u = score(S, sc, sub=sub)
                summary(f"subset {gl}, {vl}", len(sc), t, nd, u)
        if i == 0 and ed in QUAL:
            for s, (y0, y1), txt in QUAL[ed]:
                r = rates(S[s], y0, y1)
                print(f"  qualitative (not scored): {s} {y0}-{y1} text '{txt}': " +
                      " ".join(f"{d}={r[d]:+.2f}" for d in DEFS))
        if i == 0 and ed == "GCB2020":
            print("  absolute 10-year trends 2010-2019, GtC/yr per yr (S3.2.1 p.3296; * = match):")
            for s, pub, dec in ABS2020:
                r = abs_rates({y: v / 1000 for y, v in S[s].items()}, 2010, 2019)
                print((f"    {s:6s} pub {pub:+.{dec}f} | " + " ".join(
                    f"{d}={r[d]:+.4f}{'*' if abs(rnd(r[d], dec) - pub) < 1e-9 else ' '}" for d in DEFS)).rstrip())
        if ed == "GCB2025":
            ex = [c for c in cells if not (c[0] == "EU27" and c[1] == (2005, 2014))]
            t4, _, nd4, u4 = score(S, ex)
            summary("excluding the Table 9 EU27 2005-2014 cell (printed +2.2 %)", len(ex), t4, nd4, u4)
