"""Table 9 sensitivity: national file version and World definition (11-year ln-OLS window).

usage: python table9_variants.py GLOBAL.xlsx NATIONAL.xlsx
"""
import sys
import numpy as np
import openpyxl


def load(path, sheet, key):
    rows = list(openpyxl.load_workbook(path, read_only=True, data_only=True)[sheet].iter_rows(values_only=True))
    for r in rows:
        if r and all(k in r for k in key):
            hdr = r
            break
    return hdr, {int(r[0]): r for r in rows if isinstance(r[0], (int, float))}


gh, gd = load(sys.argv[1], "Global Carbon Budget", ["Year", "cement carbonation sink"])
nh, nd = load(sys.argv[2], "Territorial Emissions", ["World", "China"])
ny = np.arange(2003, 2024)
gcol = lambda lab: np.array([float(gd[y][gh.index(lab)]) * 1000 for y in ny])
ncol = lambda lab: np.array([float(nd[y][nh.index(lab)]) for y in ny])
EF = gcol("fossil emissions excluding carbonation") - gcol("cement carbonation sink")
N = {k: ncol(k) for k in ["World", "China", "USA", "EU27", "India", "OECD", "Non-OECD", "Bunkers"]}
paper = {2004: [2.4, 7.5, -1.4, -1.8, 6.4, -0.9, 4.9, 2.6, 1.9],
         2014: [0.6, 1.9, -1.2, -2.1, 3.6, -1.4, 1.8, -1.6, 0.4]}
names = ["World", "China", "USA", "EU27", "India", "OECD", "Non-OECD", "IAS", "Rest"]


def slope(s, a, b):
    m = (ny >= a) & (ny <= b)
    return 100 * np.polyfit(ny[m], np.log(s[m]), 1)[0]


for wname, W in [("World = global EFOS incl. carbonation", EF), ("World = national World (excl. carbonation)", N["World"])]:
    reg = dict(World=W, China=N["China"], USA=N["USA"], EU27=N["EU27"], India=N["India"], OECD=N["OECD"],
               **{"Non-OECD": N["Non-OECD"]}, IAS=N["Bunkers"],
               Rest=W - N["China"] - N["USA"] - N["EU27"] - N["India"] - N["Bunkers"])
    cnt = 0
    print(wname)
    for a, pv in paper.items():
        cells = []
        for nm, p in zip(names, pv):
            v = slope(reg[nm], a - 1, a + 9)
            ok = abs(round(v + 1e-12, 1) - p) < 1e-9
            cnt += ok
            cells.append(f"{nm}={v:.3f}({p:g}{'' if ok else ' X'})")
        print(f"  {a}-{a + 9}: " + "  ".join(cells))
    print(f"  matched {cnt}/18")
nox = N["Non-OECD"] - N["China"]
print("Non-OECD excl. China (11y):", round(slope(nox, 2003, 2013), 3), round(slope(nox, 2013, 2023), 3))
