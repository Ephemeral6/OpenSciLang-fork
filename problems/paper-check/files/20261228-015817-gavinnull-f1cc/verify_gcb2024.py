"""Independent recomputation of GCB2024 (ESSD 17, 965-1039, 2025) Tables 7, 8, 9
and selected text numbers from the ICOS GCB2024 data files.

usage: python verify_gcb2024.py Global_Carbon_Budget_2024_v1.1.xlsx \
           National_Fossil_Carbon_Emissions_2024v1.01.xlsx
needs: numpy, openpyxl
"""
import sys
import numpy as np
import openpyxl


def sheet_rows(path, name):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return list(wb[name].iter_rows(values_only=True))


def table_by_year(rows, header_row_contains):
    """Return (header, {year: row}) for the first row whose col0 == 'Year'
    or which contains the given label."""
    for k, r in enumerate(rows):
        if r and r[0] == header_row_contains:
            hdr = r
            data = {}
            for rr in rows[k + 1:]:
                if isinstance(rr[0], (int, float)):
                    data[int(rr[0])] = rr
            return hdr, data
    raise KeyError(header_row_contains)


def col(data, hdr, label, years):
    j = hdr.index(label)
    return np.array([np.nan if data[y][j] is None else float(data[y][j]) for y in years])


def r01(x):
    return round(x + 1e-12, 1)


def r5(x):
    return 5 * round(x / 5)


gpath, npath = sys.argv[1], sys.argv[2]

# ---------------- Table 7 ----------------
rows = sheet_rows(gpath, "Global Carbon Budget")
hdr, d = table_by_year(rows, "Year")
yrs = np.arange(1959, 2024)
FEX = col(d, hdr, "fossil emissions excluding carbonation", yrs)
CARB = col(d, hdr, "cement carbonation sink", yrs)
EF = FEX - CARB
EL = col(d, hdr, "land-use change emissions", yrs)
GA = col(d, hdr, "atmospheric growth", yrs)
SO = col(d, hdr, "ocean sink", yrs)
SL = col(d, hdr, "land sink", yrs)
BIMf = col(d, hdr, "budget imbalance", yrs)
BIM = EF + EL - (GA + SO + SL)
print("max |BIM(formula) - BIM(file)| =", np.nanmax(np.abs(BIM - BIMf)))

periods7 = [(1960, 1969), (1970, 1979), (1980, 1989), (1990, 1999), (2000, 2009), (2014, 2023), (2023, 2023)]
paper7 = {
    "EFOS": [3, 4.7, 5.5, 6.4, 7.8, 9.7, 10.1],
    "ELUC": [1.6, 1.4, 1.4, 1.6, 1.4, 1.1, 1.0],
    "Total": [4.6, 6.1, 6.9, 7.9, 9.2, 10.8, 11.1],
    "GATM": [1.7, 2.8, 3.4, 3.1, 4.0, 5.2, 5.9],
    "SOCEAN": [1.2, 1.5, 1.9, 2.1, 2.3, 2.9, 2.9],
    "SLAND": [1.2, 2.0, 1.8, 2.5, 2.8, 3.2, 2.3],
    "BIM": [0.5, -0.1, -0.2, 0.1, 0.0, -0.4, 0.0],
    "EFOS_excl_carb(footnote)": [3, 4.7, 5.5, 6.4, 7.9, 9.9, 10.3],
}
series7 = {"EFOS": EF, "ELUC": EL, "Total": EF + EL, "GATM": GA, "SOCEAN": SO,
           "SLAND": SL, "BIM": BIM, "EFOS_excl_carb(footnote)": FEX}
print("\n== Table 7 (GtC/yr, decadal means; paper vs recomputed) ==")
n7 = m7 = 0
for k, ser in series7.items():
    out = []
    for (a, b), p in zip(periods7, paper7[k]):
        v = ser[(yrs >= a) & (yrs <= b)].mean()
        ok = abs(r01(v) - p) < 1e-9
        if not k.startswith("EFOS_excl"):
            n7 += 1
            m7 += ok
        out.append(f"{a}-{b}:{v:.3f}->{r01(v):g}/{p:g}{'' if ok else ' X'}")
    print(f"{k:26s}", "  ".join(out))
print(f"Table 7 main cells matched: {m7}/{n7}")
# negative control: EFOS without subtracting carbonation
neg = sum(abs(r01(FEX[(yrs >= a) & (yrs <= b)].mean()) - p) < 1e-9 for (a, b), p in zip(periods7, paper7["EFOS"]))
print(f"negative control (EFOS row using excl-carbonation series): {neg}/7")
print("2023 cement carbonation sink (GtC):", round(CARB[-1], 3))
print("EFOS 2023-2022 (GtC):", round(EF[-1] - EF[-2], 3), " growth %:", round(100 * (EF[-1] / EF[-2] - 1), 2))

# ---------------- Table 8 ----------------
rows = sheet_rows(gpath, "Historical Budget")
hdr, d = table_by_year(rows, "Year")
hy = np.arange(1750, 2024)
H = {k: col(d, hdr, lab, hy) for k, lab in [
    ("FEX", "fossil emissions excluding carbonation"), ("ELUC", "land-use change emissions"),
    ("GATM", "atmospheric growth"), ("SOCEAN", "ocean sink"), ("SLAND", "land sink"),
    ("CARB", "cement carbonation sink")]}
for k, v in H.items():
    first = hy[~np.isnan(v)][0]
    print(f"Historical Budget column {k}: first non-empty year {first}")
Hn = {k: np.nan_to_num(v) for k, v in H.items()}
Hn["EFOS"] = Hn["FEX"] - Hn["CARB"]
periods8 = [(1750, 2023), (1850, 2014), (1850, 2023), (1960, 2023)]
paper8 = {
    "EFOS": [490, 400, 490, 410], "ELUC": [255, 215, 225, 90], "Total": [745, 615, 710, 500],
    "GATM": [305, 235, 285, 220], "SOCEAN": [195, 160, 185, 130], "SLAND": [245, 190, 220, 150],
    "BIM": [0, 30, 25, 0]}
print("\n== Table 8 (GtC cumulative; ELUC 1750-2023 includes +30 GtC for 1750-1850 per Supplement S.2) ==")
n8 = m8 = 0
res8 = {}
for (a, b) in periods8:
    m = (hy >= a) & (hy <= b)
    s = {k: Hn[k][m].sum() for k in ("EFOS", "ELUC", "GATM", "SOCEAN", "SLAND")}
    if a == 1750:
        s["ELUC"] += 30.0
    s["Total"] = s["EFOS"] + s["ELUC"]
    s["BIM"] = s["Total"] - s["GATM"] - s["SOCEAN"] - s["SLAND"]
    res8[(a, b)] = s
for k in paper8:
    out = []
    for (a, b), p in zip(periods8, paper8[k]):
        v = res8[(a, b)][k]
        ok = r5(v) == p
        n8 += 1
        m8 += ok
        out.append(f"{a}-{b}:{v:.1f}->{r5(v)}/{p}{'' if ok else ' X'}")
    print(f"{k:7s}", "  ".join(out))
print(f"Table 8 cells matched: {m8}/{n8}")

# ---------------- Table 9 and text growth rates ----------------
rows = sheet_rows(npath, "Territorial Emissions")
hdr = None
for k, r in enumerate(rows):
    if r and "World" in r and "China" in r:
        hdr = r
        start = k + 1
        break
nd = {int(r[0]): r for r in rows[start:] if isinstance(r[0], (int, float))}
ny = np.arange(1990, 2024)


def ncol(lab):
    j = hdr.index(lab)
    return np.array([float(nd[y][j]) for y in ny])


N = {lab: ncol(lab) for lab in ["World", "China", "USA", "EU27", "India", "OECD", "Non-OECD", "Bunkers"]}
gEF = {int(y): v * 1000 for y, v in zip(yrs, EF)}
gFEX = {int(y): v * 1000 for y, v in zip(yrs, FEX)}
print("\nNational 'World' vs global file (MtC), 2023:", round(N["World"][-1], 2),
      " global EFOS incl. carbonation:", round(gEF[2023], 2), " excl.:", round(gFEX[2023], 2))
Wg = np.array([gEF[int(y)] for y in ny])
reg = {
    "World": Wg, "China": N["China"], "USA": N["USA"], "EU27": N["EU27"], "India": N["India"],
    "OECD": N["OECD"], "Non-OECD": N["Non-OECD"], "IAS": N["Bunkers"],
    "Rest": Wg - N["China"] - N["USA"] - N["EU27"] - N["India"] - N["Bunkers"],
}
paper9 = {
    (2004, 2013): [2.4, 7.5, -1.4, -1.8, 6.4, -0.9, 4.9, 2.6, 1.9],
    (2014, 2023): [0.6, 1.9, -1.2, -2.1, 3.6, -1.4, 1.8, -1.6, 0.4],
}
names = list(reg)


def days(y):
    return 366 if (y % 4 == 0 and (y % 100 != 0 or y % 400 == 0)) else 365


def rate(series, a, b, method, leap):
    m = (ny >= a) & (ny <= b)
    yy = ny[m]
    e = series[m].astype(float)
    if leap:
        e = e / np.array([days(int(y)) for y in yy]) * 365.0
    if method == "ols":
        return 100 * np.polyfit(yy, np.log(e), 1)[0]
    if method == "cagr":
        return 100 * ((e[-1] / e[0]) ** (1 / (len(e) - 1)) - 1)
    if method == "meanyoy":
        return 100 * np.mean(e[1:] / e[:-1] - 1)
    if method == "logdiff":
        return 100 * (np.log(e[-1]) - np.log(e[0])) / (len(e) - 1)


print("\n== Table 9 (%/yr): matches out of 18 per definition ==")
variants = []
for method in ("ols", "cagr", "meanyoy", "logdiff"):
    for pre in (0, 1):
        for leap in (False, True):
            variants.append((method, pre, leap))
best = None
for method, pre, leap in variants:
    cnt = 0
    miss = []
    vals = {}
    for (a, b), pv in paper9.items():
        for nm, p in zip(names, pv):
            v = rate(reg[nm], a - pre, b, method, leap)
            vals[(a, nm)] = v
            if abs(r01(v) - p) < 1e-9:
                cnt += 1
            else:
                miss.append(f"{nm} {a}-{b}: {v:.3f} vs {p}")
    label = f"{method:8s} window={'11y (incl. previous year)' if pre else '10y'} leap={leap}"
    print(f"{label:52s} {cnt}/18   misses: {'; '.join(miss)}")
    if best is None or cnt > best[0]:
        best = (cnt, label, vals)

for (method, pre, leap) in [("ols", 0, False), ("ols", 1, False)]:
    print(f"\nFull Table 9 values, {method} window={'11y' if pre else '10y'} leap={leap}:")
    for (a, b), pv in paper9.items():
        cells = []
        for nm, p in zip(names, pv):
            v = rate(reg[nm], a - pre, b, method, leap)
            cells.append(f"{nm}={v:.3f}({p:g}{'' if abs(r01(v) - p) < 1e-9 else ' X'})")
        print(f"  {a}-{b}: " + "  ".join(cells))

# World row using national 'World' column instead of global file
for (a, b), pv in paper9.items():
    print(f"World from national file {a}-{b} (ols 10y): {rate(N['World'], a, b, 'ols', False):.3f}  "
          f"(11y: {rate(N['World'], a - 1, b, 'ols', False):.3f}); paper {pv[0]}")

# Section 3.1.2 decadal world growth rates
wall = np.array([gEF[int(y)] for y in yrs])
print("\n== Sect. 3.1.2 world decadal growth (%/yr), paper vs ols10 / ols11 ==")
for (a, b), p in zip([(1960, 1969), (1970, 1979), (1980, 1989), (1990, 1999), (2000, 2009), (2014, 2023)],
                     [4.3, 3.2, 1.6, 1.0, 2.8, 0.6]):
    m10 = (yrs >= a) & (yrs <= b)
    m11 = (yrs >= a - 1) & (yrs <= b)
    v10 = 100 * np.polyfit(yrs[m10], np.log(wall[m10]), 1)[0]
    v11 = 100 * np.polyfit(yrs[m11], np.log(wall[m11]), 1)[0]
    print(f"  {a}-{b}: paper {p}  ols10 {v10:.3f}  ols11 {v11:.3f}")

# Sect. 4: non-OECD excluding China
nox = N["Non-OECD"] - N["China"]
for (a, b), p in [((2004, 2013), 3.0), ((2014, 2023), 1.7)]:
    print(f"Non-OECD excl. China {a}-{b}: paper {p}  ols10 {rate(nox, a, b, 'ols', False):.3f}  "
          f"ols11 {rate(nox, a - 1, b, 'ols', False):.3f}")
print("China share of non-OECD 2023 (%):", round(100 * N["China"][-1] / N["Non-OECD"][-1], 2), " paper 47")

# Sect. 3.1.3: 2023 growth (2022, 2023 not leap years) and shares
print("\n== Sect. 3.1.3, 2023 vs 2022 growth (%) and 2023 shares of world (%) ==")
for nm, pg, ps in [("World", 1.4, None), ("China", 4.9, 31), ("USA", -3.3, 13), ("India", 8.2, 8),
                   ("EU27", -8.4, 7), ("Rest", None, None), ("IAS", 9.5, 3)]:
    s = reg[nm]
    g = 100 * (s[-1] / s[-2] - 1)
    sh = 100 * s[-1] / reg["World"][-1]
    print(f"  {nm:6s} growth {g:6.2f} (paper {pg})  share {sh:5.2f} (paper {ps})")
four = sum(reg[k][-1] for k in ("China", "USA", "India", "EU27")) / reg["World"][-1] * 100
rest_incl = 100 - four
ri = reg["Rest"] + reg["IAS"]
print(f"  four regions share {four:.2f} (paper 59); rest incl. bunkers share {rest_incl:.2f} (paper 41); "
      f"rest incl. bunkers growth {100 * (ri[-1] / ri[-2] - 1):.2f} (paper +0.7)")
# same with the national 'World' column (excludes the carbonation sink) as denominator
NW = N["World"]
print("  -- denominator = national 'World' (excl. carbonation sink) --")
for nm, ps in [("China", 31), ("USA", 13), ("India", 8), ("EU27", 7), ("Bunkers", 3)]:
    print(f"  {nm:7s} share {100 * N[nm][-1] / NW[-1]:.4f} (paper {ps})")
four_n = sum(N[k] for k in ("China", "USA", "India", "EU27"))
rest_n = NW - four_n
print(f"  four regions share {100 * four_n[-1] / NW[-1]:.2f} (paper 59); rest incl. bunkers share "
      f"{100 * rest_n[-1] / NW[-1]:.2f} (paper 41); rest incl. bunkers growth "
      f"{100 * (rest_n[-1] / rest_n[-2] - 1):.2f} (paper +0.7); national World growth "
      f"{100 * (NW[-1] / NW[-2] - 1):.2f}")
