"""Independent check of PWT csh_x for IRQ 1985-2007, ZWE 1954-66 and GEO 1991-97 in PWT 9.0-11.0.

Data (official files, CC BY 4.0, Groningen Growth and Development Centre):
  GGDC:        https://www.rug.nl/ggdc/docs/pwt90.xlsx, pwt91.xlsx, pwt100.xlsx
  DataverseNL: https://dataverse.nl/api/access/datafile/354095  (pwt1001.xlsx, doi:10.34894/QT5BCC)
               https://dataverse.nl/api/access/datafile/554105  (pwt110.xlsx,  doi:10.34894/FABVLR)
               https://dataverse.nl/api/access/datafile/354094  (pwt1001-trade-detail.dta)
               https://dataverse.nl/api/access/datafile/554023  (pwt110_trade_detail.dta)
Usage: pip install pandas openpyxl numpy ; python -I pwt_csh_x_verify.py DATA_DIR
Files missing from DATA_DIR are downloaded into it.
"""
import os, sys, urllib.request
import numpy as np
import pandas as pd

d = sys.argv[1]
SRC = {"9.0": ("pwt90.xlsx", "https://www.rug.nl/ggdc/docs/pwt90.xlsx"),
       "9.1": ("pwt91.xlsx", "https://www.rug.nl/ggdc/docs/pwt91.xlsx"),
       "10.0": ("pwt100.xlsx", "https://www.rug.nl/ggdc/docs/pwt100.xlsx"),
       "10.01": ("pwt1001.xlsx", "https://dataverse.nl/api/access/datafile/354095"),
       "11.0": ("pwt110.xlsx", "https://dataverse.nl/api/access/datafile/554105")}
TD = {"10.01": ("pwt1001-trade-detail.dta", "https://dataverse.nl/api/access/datafile/354094"),
      "11.0": ("pwt110_trade_detail.dta", "https://dataverse.nl/api/access/datafile/554023")}


def fetch(name, url):
    p = os.path.join(d, name)
    if not os.path.exists(p):
        urllib.request.urlretrieve(url, p)
    return p


data = {}
for v, (f, u) in SRC.items():
    x = pd.read_excel(fetch(f, u), sheet_name="Data")
    x.columns = [c.lower() for c in x.columns]
    data[v] = x.set_index(["countrycode", "year"]).sort_index()
    print(v, f, "rows", len(x))
fmt = lambda z: f"{z:.4g}"
pd.set_option("display.width", 250, "display.max_columns", 30)


def show(s):
    print("\n".join(line.rstrip() for line in str(s).splitlines()))


def col(v, c, var, yrs):
    return [data[v][var].get((c, y), np.nan) for y in yrs]


# 0. Exact comparison of 10.0 and 10.01 (whole table, not rounded)
a, b = data["10.0"]["csh_x"], data["10.01"]["csh_x"]
same_idx = a.index.equals(b.index)
a, b = a.align(b, join="outer")
both = a.notna() & b.notna()
print("\n=== 10.0 vs 10.01 csh_x: same index", same_idx,
      "| non-missing in both", int(both.sum()), "| missing in exactly one", int((a.isna() ^ b.isna()).sum()),
      "| exactly equal", int((a[both] == b[both]).sum()), "| max abs diff", float((a[both] - b[both]).abs().max()))
oa, ob = (data[v]["i_outlier"].fillna("missing").astype(str) for v in ("10.0", "10.01"))
print("10.0 vs 10.01 i_outlier: differing rows", int((oa != ob).sum()), "| 10.01 counts", ob.value_counts().to_dict())

# 1. csh_x and i_outlier by version
for c, yrs in (("IRQ", range(1985, 2008)), ("ZWE", range(1954, 1967)), ("GEO", range(1991, 1998))):
    t = pd.DataFrame({f"x{v}": col(v, c, "csh_x", yrs) for v in SRC}, index=list(yrs))
    for v in SRC:
        t[f"out{v}"] = [str(s)[:3] for s in col(v, c, "i_outlier", yrs)]
    t["log10(9.1/10.01)"] = np.log10(t["x9.1"] / t["x10.01"])
    t["11.0/10.01-1 %"] = 100 * (t["x11.0"] / t["x10.01"] - 1)
    if c == "IRQ":
        t["xr10.01"] = col("10.01", c, "xr", yrs)
        t["log10(xr/0.311)"] = np.log10(t["xr10.01"] / 0.311)
        t["diff"] = t["log10(9.1/10.01)"] - t["log10(xr/0.311)"]
    print(f"\n=== {c} csh_x (out = i_outlier, first 3 letters)")
    show(t.to_string(float_format=fmt))

# 2. Expenditure shares, every year of the anomalous spells: 10.01 sum, and c+i+g vs x+m+r in 9.1 and 10.01
print("\n=== Expenditure shares: sum6 = c+i+g+x+m+r (10.01); cig = c+i+g; xmr = x+m+r")
for c, yrs in (("IRQ", range(1990, 2004)), ("ZWE", range(1953, 1966)), ("GEO", range(1992, 1997))):
    s1, s0 = data["10.01"].loc[c].reindex(yrs), data["9.1"].loc[c].reindex(yrs)
    t = pd.DataFrame({"sum6_10.01": s1[["csh_c", "csh_i", "csh_g", "csh_x", "csh_m", "csh_r"]].sum(axis=1, min_count=6),
                      "cig_9.1": s0.csh_c + s0.csh_i + s0.csh_g, "cig_10.01": s1.csh_c + s1.csh_i + s1.csh_g,
                      "xmr_9.1": s0.csh_x + s0.csh_m + s0.csh_r, "xmr_10.01": s1.csh_x + s1.csh_m + s1.csh_r,
                      "x_9.1": s0.csh_x, "m_9.1": s0.csh_m, "r_9.1": s0.csh_r,
                      "x_10.01": s1.csh_x, "m_10.01": s1.csh_m, "r_10.01": s1.csh_r})
    print(c); show(t.to_string(float_format=fmt))

# 3. Whole-table screen: csh_x below own-country median by >= 10^2.5
print("\n=== Screen csh_x <= country median / 10^2.5")
for v, x in data.items():
    s = x["csh_x"].dropna()
    pos = s[s > 0]
    hit_pos = pos[np.log10(pos / pos.groupby(level=0).transform("median")) <= -2.5]
    hit_all = s[s <= s.groupby(level=0).transform("median") / 10 ** 2.5]
    nonpos = s[s <= 0]
    print(f"{v}: positive-only {len(hit_pos)} | incl. non-positive {len(hit_all)} | non-positive values {len(nonpos)} "
          f"{sorted(f'{c}{y}' for c, y in nonpos.index)}")
    print("   positive-only by country:", hit_pos.groupby(level=0).size().to_dict())

# 4. Control: country-years with 0 <= csh_x < 1e-3 per version
print("\n=== Control: country-years with |csh_x| < 1e-3")
for v, x in data.items():
    s = x["csh_x"].dropna()
    sm = s[s.abs() < 1e-3]
    print(v, "non-missing", len(s), "median", round(s.median(), 4), "small", len(sm), sm.groupby(level=0).size().to_dict())

print("\n=== VEN csh_x 2016-2019")
for v in SRC:
    print(v, [fmt(z) for z in col(v, "VEN", "csh_x", range(2016, 2020))])

# 5. Trade detail (BEC categories), every year of the anomalous spells; x3% = csh_x3/csh_x, zero = # zero components
for v, (f, u) in TD.items():
    td = pd.read_stata(fetch(f, u))
    td["year"] = td["year"].astype(int)
    td = td.set_index(["countrycode", "year"])
    print(f"\n=== {f}: csh_x and BEC components csh_x1..csh_x6")
    for c, yrs in (("IRQ", range(1990, 2004)), ("ZWE", range(1953, 1966)), ("GEO", range(1993, 1996))):
        s = td.loc[c].reindex(yrs)[["csh_x"] + [f"csh_x{i}" for i in range(1, 7)]]
        s["x3%"] = 100 * s.csh_x3 / s.csh_x
        s["zero"] = (s[[f"csh_x{i}" for i in range(1, 7)]] == 0).sum(axis=1)
        print(c); show(s.to_string(float_format=fmt))
