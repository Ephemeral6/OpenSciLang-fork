"""Independent re-check of selected claims in legacy-016450d9c51c
(Cochran, Wagner-Riddle & Eichelmann 2026, Biogeosciences 23, 5313-5357).

Usage: python -I verify.py PATH_TO_bg-23-5313-2026.xml
Only the Python standard library and numpy are used. Values in DATA were
transcribed by hand from the JATS XML Tables A2, A3, A4, A6 (row order kept).
"""
import itertools, math, re, sys, statistics
import xml.etree.ElementTree as ET
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")
TOL = 0.005 + 1e-9   # printed values have two decimals

# ---------------------------------------------------------------- data
# (study, PFT, value, tag). tag: 'G' = global study with >50 sites,
# 'R' = range or inequality (value is an interval), '' = ordinary.
GLOBAL = {"Nelson2020": 251, "Xue2023": 57, "Maes2020": 86, "Wang2026": 368, "Cao2022": 86}
LI19 = [  # Table A2
    ("Li2019", "ENF", 0.75), ("Li2019", "CRO", 0.62), ("Li2019", "GRA", 0.56),
    ("Li2019", "DBF", 0.80), ("Li2019", "EBF", 0.54), ("Li2019", "WSA", 0.61),
    ("HuLei2021", "CRO", 0.59), ("HuLei2021", "CRO", 0.44),
    ("Ohkubo2023", "WET", 0.56),
    ("Scott2021", "DBF", 0.36), ("Scott2021", "GRA", 0.78),
    ("Nie2021", "Misc.", 0.73),          # 5 PFT labels, one value (all 36 forest sites)
    ("Wang2026", "Misc.", 0.61), ("Maes2020", "Misc.", 0.66),
    ("RestrepoCoupe2023", "DBF", 0.86),
]
PP18 = [  # Table A3
    ("PerezPriego2018", "SAV", (0.20, 0.40)),
    ("Nelson2020", "Misc.", 0.45),
    ("HuLei2021", "CRO", 0.46),
    ("Liu2022a", "CRO", None),            # T/ET cell empty in Table A3
    ("Lowry2021", "WET", 0.34), ("Lowry2021", "WET", 0.23), ("Lowry2021", "ENF", 0.55),
    ("Reich2024", "WSA", 0.60),
]
TEA18 = [  # Table A4
    ("Nelson2018", "DBF", 0.77),
    ("DAcunha2024", "CRO", 0.61), ("DAcunha2024", "DBF", 0.60), ("DAcunha2024", "GRA", 0.67),
    ("DAcunha2024", "WSA", 0.71), ("DAcunha2024", "Misc.", 0.63),
    # Nelson 2020: PFT DBF GRA ENF Misc., five numbers 0.70 0.67 0.62 0.77 0.83,
    # calculation "Annual mean / Peak seasonal": Misc. is 0.77 (annual) or 0.83 (peak).
    ("Nelson2020", "DBF", 0.70), ("Nelson2020", "GRA", 0.67), ("Nelson2020", "ENF", 0.62),
    ("Nelson2020", "Misc.", 0.77), ("Nelson2020", "Misc.", 0.83),
    ("HuLei2021", "CRO", 0.77), ("HuLei2021", "CRO", 0.71),
    ("PaulLimoges2022", "CRO", 0.73), ("PaulLimoges2022", "CRO", 0.75),
    ("Li2024e", "ENF", 0.69),
    ("Liu2022a", "CRO", (0.85, 1.00)),     # ">0.85"
    ("Rasanen2022", "SAV", 0.61), ("Raghav2022", "CRO", 0.76),
    ("Scott2021", "DBF", 0.74), ("Scott2021", "GRA", 0.46),
    ("Wang2022", "CRO", 0.78), ("Wang2022", "DBF", 0.72),
    ("Xue2023", "CRO", 0.33), ("Xue2023", "EBF", 0.78), ("Xue2023", "ENF", 0.74),
    ("Xue2023", "DBF", 0.70), ("Xue2023", "GRA", 0.75), ("Xue2023", "MF", 0.51),
    ("Xue2023", "OSH", 0.34), ("Xue2023", "SAV", 0.76), ("Xue2023", "WSA", 0.67),
    ("Xue2023", "Misc.", 0.61),
    ("Kibler2023", "DBF", (0.87, 0.92)), ("Kibler2023", "WSA", (0.72, 0.80)),
    ("ElMadany2021", "SAV", 0.69), ("Zhang2025a", "CRO", 0.66),
    ("BastosCampos2025", "CRO", 0.78), ("Liu2025", "OSH", 0.59),
    ("Wang2026", "Misc.", 0.63),
]
SB17 = [  # Table A6
    ("MacBean2020", "OSH", 0.44), ("MacBean2020", "SAV", 0.62), ("MacBean2020", "GRA", 0.51),
    ("HuLei2021", "CRO", 0.70), ("HuLei2021", "CRO", 0.64),
    ("Ma2020", "SAV", 0.74), ("Ma2020", "GRA", 0.66),
    ("Scott2021", "DBF", 0.40), ("Sun2019", "OSH", 0.49),
]
# Table 2 printed cells (N, mean, SD or None)
T2 = {
    "LI19": {"GRA": (2, .67, .16), "EBF": (1, .54, None), "CRO": (3, .55, .10), "ENF": (1, .75, None),
             "WET": (1, .56, None), "DBF": (2, .58, .31), "WSA": (1, .61, None), "Misc.": (2, .70, .05)},
    "PP18": {"CRO": (2, .66, .28), "ENF": (1, .55, None), "WET": (2, .29, .08), "WSA": (1, .60, None),
             "Misc.": (1, .45, None)},
    "TEA18": {"GRA": (4, .64, .12), "EBF": (1, .78, None), "CRO": (11, .70, .14), "ENF": (3, .68, .60),
              "MF": (1, .51, None), "DBF": (6, .71, .06), "SAV": (3, .69, .08), "OSH": (2, .47, .18),
              "WSA": (2, .69, .03), "Misc.": (3, .67, .09)},
    "SB17": {"GRA": (2, .59, .11), "CRO": (2, .67, .04), "DBF": (1, .40, None), "SAV": (2, .68, .09),
             "OSH": (2, .47, .04)},
}
TABLES = {"LI19": LI19, "PP18": PP18, "TEA18": TEA18, "SB17": SB17}


def expand(val):
    """Point values for a candidate; intervals -> fine grid."""
    if val is None:
        return []
    if isinstance(val, tuple):
        lo, hi = val
        return [round(lo + k * 0.005, 4) for k in range(int(round((hi - lo) / 0.005)) + 1)]
    return [val]


def matches(xs, mean, sd, ddof):
    m = sum(xs) / len(xs)
    if abs(m - mean) > TOL:
        return False
    if sd is None:
        return True
    if len(xs) - ddof <= 0:
        return False
    s = math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - ddof))
    return abs(s - sd) <= TOL


def search(method, pft, n, mean, sd, ddof, extra=None):
    cands = [c for c in TABLES[method] if c[1] == pft]
    if extra:
        cands = cands + extra
    sols = []
    for combo in itertools.combinations(range(len(cands)), n):
        rows = [cands[i] for i in combo]
        # Nelson 2020 Misc. has two alternative numbers; use at most one
        if sum(1 for r in rows if r[0] == "Nelson2020" and r[1] == "Misc.") > 1:
            continue
        grids = [expand(r[2]) for r in rows]
        if any(not g for g in grids):
            continue
        ok_vals = None
        for xs in itertools.product(*grids):
            if matches(xs, mean, sd, ddof):
                ok_vals = xs
                break
        if ok_vals is not None:
            sols.append(([r[0] for r in rows], ok_vals))
    return cands, sols


def section(t):
    print("\n" + "=" * 8 + " " + t)


# ---------------------------------------------------------------- CE1
section("CE1: max sample SD of three values in [0,1] with mean in [0.675,0.685]")
best = 0.0
xs = np.linspace(0, 1, 1001)
X, Y = np.meshgrid(xs, xs)
for m in np.linspace(0.675, 0.685, 21):
    Z = 3 * m - X - Y
    ok = (Z >= 0) & (Z <= 1)
    v = np.where(ok, ((X - m) ** 2 + (Y - m) ** 2 + (Z - m) ** 2) / 2, -1)
    best = max(best, float(np.sqrt(v.max())))
print(f"grid max sample SD = {best:.4f}; printed 0.60 needs >= 0.595 -> possible: {best >= 0.595}")
# analytic extreme point for mean m: (1, 1, 3m-2) gives the largest spread when 3m-2 >= 0
m = 0.68
pt = (1, 1, 3 * m - 2)
print("extreme point (1,1,0.04) sample SD =", round(statistics.stdev(pt), 4))
enf = [r[2] for r in TEA18 if r[1] == "ENF"]
print("Table A4 ENF values", enf, "mean", round(statistics.mean(enf), 4),
      "sample SD", round(statistics.stdev(enf), 4), "pop SD", round(statistics.pstdev(enf), 4))
# negative control: if the printed SD were 0.06 the same test must say 'possible'
print("neg. control (SD 0.06 possible?):", best >= 0.055)

# ---------------------------------------------------------------- CE2
section("CE2: PP18 CRO 0.66 (0.28), N=2")
cro = [r for r in PP18 if r[1] == "CRO"]
print("Table A3 CRO rows:", cro)
numeric = [r[2] for r in cro if isinstance(r[2], float)]
xs2 = [round(0.46 + k * 1e-4, 4) for k in range(int((1 - 0.46) / 1e-4) + 1)]
feas = [x for x in np.round(np.arange(0, 1.00005, 1e-4), 4) if matches((0.46, x), .66, .28, 1)]
print("numeric CRO values:", numeric)
print(f"second value x making (0.46, x) print as 0.66 (0.28): [{min(feas):.4f}, {max(feas):.4f}]")
print("with population SD instead:", [x for x in np.round(np.arange(0, 1.00005, 1e-3), 3)
                                       if matches((0.46, x), .66, .28, 0)][:3], "...")
print("sample SD of (0.46,0.86) =", round(statistics.stdev([0.46, 0.86]), 4))
_, s = search("PP18", "CRO", 2, .66, .28, 1)
print("subset search in Table A3 only:", s or "no solution")
_, s = search("PP18", "CRO", 2, .66, .28, 1, extra=[("injected", "CRO", 0.86)])
print("neg. control, inject 0.86:", s)
section("CE2b: LI19 DBF 0.58 (0.31), N=2")
dbf = [r for r in LI19 if r[1] == "DBF"]
print("Table A2 DBF rows:", dbf)
_, s = search("LI19", "DBF", 2, .58, .31, 1)
print("N=2 solutions:", s)
_, s = search("LI19", "DBF", 3, .58, .31, 1)
print("N=3 with all three rows reproduces 0.58 (0.31)?", bool(s))
three = [0.80, 0.36, 0.86]
print("all three DBF values: mean", round(statistics.mean(three), 4), "SD", round(statistics.stdev(three), 4))

# ---------------------------------------------------------------- CE3 (subset search)
section("CE3: subset search for every non-empty cell of LI19, PP18, TEA18, SB17")
rows_out = []
for method, cells in T2.items():
    for pft, (n, mean, sd) in cells.items():
        for ddof in (1, 0):
            cands, sols = search(method, pft, n, mean, sd, ddof)
            glob = [any(st in GLOBAL for st in sol[0]) for sol in sols]
            rows_out.append((method, pft, n, mean, sd, ddof, len(cands), sols, glob))
for method, pft, n, mean, sd, ddof, nc, sols, glob in rows_out:
    if sd is None and ddof == 0:
        continue
    tag = ("no solution" if not sols else
           "ALL solutions use a global study" if all(glob) else
           "some solution without global study" if any(glob) else "no global study needed")
    print(f"{method:5s} {pft:5s} N={n:2d} {mean:.2f} ({'-' if sd is None else f'{sd:.2f}'}) "
          f"ddof={ddof} cands={nc} sols={len(sols)} -> {tag}")
    for st, vals in sols[:3]:
        print("        ", st, [round(v, 3) for v in vals])

# negative control: shift a correct cell's mean by +0.02 -> must find nothing
_, s = search("PP18", "WET", 2, .31, .08, 1)
print("neg. control PP18 WET mean 0.31 (0.08):", s or "no solution (expected)")
_, s = search("LI19", "GRA", 2, .69, .16, 1)
print("neg. control LI19 GRA mean 0.69 (0.16):", s or "no solution (expected)")

# ---------------------------------------------------------------- CE4
section("CE4: Eq. (8) text in the XML")
xml = sys.argv[1]
raw = open(xml, encoding="utf-8").read()
root = ET.fromstring(raw.encode("utf-8"))
def txt(e):
    return re.sub(r"\s+", " ", "".join(e.itertext())).strip()
for f in root.iter("disp-formula"):
    lab = f.find("label")
    if lab is not None and txt(lab) in ("8", "(8)"):
        print("Eq. (8) as text:", txt(f))

# ---------------------------------------------------------------- CE5
section("CE5: unique studies in Tables A1-A7")
def norm(s):
    s = s.replace("*", "")
    s = re.sub(r"\s+", "", s)
    s = s.replace("etal.", "etal.")
    return s
refs = {}
for tw in root.iter("table-wrap"):
    tid = tw.get("id") or ""
    if not tid.startswith("TA"):
        continue
    tab = re.match(r"TA(\d)", tid).group(1)
    col = "col3" if tab == "7" else "col1"
    for row in tw.iter():
        if not row.tag.endswith("row"):
            continue
        ents = {c.get("colname"): txt(c) for c in row if c.tag.endswith("entry")}
        name = ents.get(col, "")
        if not name or name in ("Reference",):
            continue
        for part in re.split(r",(?=[A-Z])", name):
            refs.setdefault(norm(part), set()).add(tab)
entries = sum(len(v) for v in refs.values())
print("unique reference strings:", len(refs))
multi = {k: sorted(v) for k, v in refs.items() if len(v) > 1}
print("appearing in >1 table:", len(multi))
for k, v in sorted(multi.items()):
    print("   ", k, v)
# per-table row count (counting split co-cited entries separately)
per = {}
for k, v in refs.items():
    for t in v:
        per[t] = per.get(t, 0) + 1
print("study-table pairs per table:", dict(sorted(per.items())), "total", entries)
print("PRISMA / text claim: 129 ->", "differs by", 129 - len(refs))
