"""Independent recheck of Zhou et al. (2019) ISPRS Annals IV-2/W5 601, Table 3 / Fig. 5.
Standard library only. Run: python -I check_bohai.py
Inputs are my own transcription of the published PDF (rendered pages 602-605)."""
from fractions import Fraction as F
from math import sqrt
import random

# Table 3 (mm/yr), page 603-604: U ± sU (GNSS), R ± sR (TG), A ± sA (GNSS+TG), S ± sS (altimetry)
TABLE3 = """
BXCS -1.28 1.33 3.3 1.7 2.02 2.16 3.52 2.04
BLHT -0.14 0.95 4.0 1.4 3.86 1.69 3.90 1.87
BBYQ -1.78 1.53 0.0 2.5 -1.78 2.93 3.19 2.28
BHLD 0.15 1.14 3.6 2.1 3.75 2.39 3.16 2.32
BQHD 1.01 1.83 2.3 1.4 3.31 2.30 3.18 2.14
BTGU -11.47 1.33 5.3 2.4 -6.17 2.73 3.04 2.66
BLKO -0.70 1.79 5.7 1.6 5.00 2.40 3.66 2.25
BZFD 0.08 1.14 3.5 1.5 3.58 1.88 3.88 1.94
BCST -0.52 1.15 4.3 1.6 3.78 1.97 3.89 1.76
"""
# Table 1 (page 602): GNSS observation span
TABLE1 = {"BXCS": "2009.12-2017.12", "BLHT": "2009.8-2017.12", "BBYQ": "2009.12-2017.12",
          "BHLD": "2009.8-2017.12", "BQHD": "2013.2-2017.12", "BTGU": "2009.4-2017.12",
          "BLKO": "2013.4-2017.12", "BZFD": "2009.5-2017.12", "BCST": "2010.1-2017.12"}

NW = ["BHLD", "BQHD"]
EDGE = ["BLKO", "BZFD", "BLHT", "BCST", "BXCS"]


def parse(text):
    T = {}
    for line in text.strip().splitlines():
        k, *v = line.split()
        T[k] = dict(zip("U sU R sR A sA S sS".split(), map(F, v)))
    return T


def mean(T, key, ks):
    return sum(T[k][key] for k in ks) / len(ks)


def eq5(T, quiet=False):
    bad_sum, bad_err = [], []
    for k, r in T.items():
        if r["A"] != r["U"] + r["R"]:
            bad_sum.append(k)
        q = sqrt(float(r["sU"]) ** 2 + float(r["sR"]) ** 2)
        if abs(q - float(r["sA"])) > 0.005 + 1e-12:
            bad_err.append((k, round(q, 4), float(r["sA"])))
    if not quiet:
        print("Eq.(5) A==U+R fails:", bad_sum, "| quadrature error mismatches (>0.005):", bad_err)
    return bad_sum, bad_err


def gaps(T, nw=NW, edge=EDGE):
    out = {}
    for key in "URAS":
        out[key] = (mean(T, key, nw), mean(T, key, edge), mean(T, key, edge) - mean(T, key, nw))
    sr = {k: T[k]["S"] - T[k]["R"] for k in T}
    m_nw = sum(sr[k] for k in nw) / len(nw)
    m_ed = sum(sr[k] for k in edge) / len(edge)
    out["S-R"] = (m_nw, m_ed, m_ed - m_nw)
    return out


def se_gap(T, skey):
    def se(ks):
        return sqrt(sum(float(T[k][skey]) ** 2 for k in ks)) / len(ks)
    return sqrt(se(NW) ** 2 + se(EDGE) ** 2)


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / sqrt(sxx * syy)


def ols(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    b = sum((a - mx) * (c - my) for a, c in zip(x, y)) / sum((a - mx) ** 2 for a in x)
    return b, my - b * mx


def ranks(v):
    s = sorted(v)
    return [s.index(t) + (s.count(t) - 1) / 2 for t in v]


def r2(v):
    return f"{float(v):.4f}"


def main():
    T = parse(TABLE3)
    print("== 1. Eq. (5) ==")
    eq5(T)

    print("\n== 2. means quoted in the text (page 604) ==")
    seven = [k for k in T if k not in ("BTGU", "BBYQ")]
    for key, printed in (("R", "3.81"), ("A", "3.61"), ("S", "3.60"), ("U", "-0.21")):
        m = mean(T, key, seven)
        print(f"seven-station mean {key}: {r2(m)} -> {round(m, 2)} printed {printed}",
              "OK" if round(m, 2) == F(printed) else "DIFF")
    g = gaps(T)
    for key in ("U", "R", "A", "S", "S-R"):
        a, b, d = g[key]
        print(f"{key:4s} NW {r2(a):>8s} EDGE {r2(b):>8s} EDGE-NW {r2(d):>8s}")
    checks = [("A NW", g["A"][0], "3.53"), ("R NW", g["R"][0], "2.95"), ("A EDGE", g["A"][1], "3.65"),
              ("R EDGE", g["R"][1], "4.16"), ("R gap", g["R"][2], "1.21"), ("A gap", g["A"][2], "0.13")]
    for name, v, printed in checks:
        print(f"{name}: {r2(v)} -> {round(v, 2)} printed {printed}", "OK" if round(v, 2) == F(printed) else "DIFF")
    # what the 0.13 would need: rounded means first?
    a_nw_r, a_ed_r = round(g["A"][0], 2), round(g["A"][1], 2)
    print("gap of rounded regional A means:", a_ed_r - a_nw_r, "(3.65-3.53)")
    print("share of R gap explained by GNSS U gap:", r2(-g["U"][2] / g["R"][2]),
          "| by altimetry S-R gap:", r2(-g["S-R"][2] / g["R"][2]))

    print("\n== 3. independent-error SE of regional gaps ==")
    for key in ("sR", "sA", "sS", "sU"):
        print(f"SE gap {key}: {se_gap(T, key):.3f}")

    print("\n== 4. Fig. 5 ==")
    order = list(T)
    x = [abs(float(T[k]["U"])) for k in order]
    y = [abs(float(T[k]["A"] - T[k]["S"])) for k in order]
    for k, yy in zip(order, y):
        print(f"  {k} |U|={abs(float(T[k]['U'])):.2f} |A-S|={yy:.2f}")
    # positive control vs text: 9.21, 4.97, 1.50, 1.34 and the rest < 0.6
    txt = {"BTGU": 9.21, "BBYQ": 4.97, "BXCS": 1.50, "BLKO": 1.34}
    assert all(abs(y[order.index(k)] - v) < 1e-9 for k, v in txt.items())
    assert all(y[i] < 0.6 for i, k in enumerate(order) if k not in txt)
    print("text station differences reproduced (9.21, 4.97, 1.50, 1.34; others < 0.6)")
    assert all(T[k]["A"] - T[k]["S"] == T[k]["U"] - (T[k]["S"] - T[k]["R"]) for k in T)
    p9 = pearson(x, y)
    keep = [i for i, k in enumerate(order) if k != "BTGU"]
    p8 = pearson([x[i] for i in keep], [y[i] for i in keep])
    sp = pearson(ranks(x), ranks(y))
    b, a = ols(x, y)
    b8, a8 = ols([x[i] for i in keep], [y[i] for i in keep])
    xs = [float(T[k]["U"]) for k in order]
    ys = [float(T[k]["A"] - T[k]["S"]) for k in order]
    print(f"Pearson r(|U|,|A-S|) 9 pts = {p9:.4f}; r^2 = {p9*p9:.4f}; without BTGU = {p8:.4f}; Spearman = {sp:.4f}")
    print(f"Pearson r(U, A-S) signed 9 pts = {pearson(xs, ys):.4f}")
    print(f"OLS |A-S| = {b:.4f}*|U| + {a:.4f}  (9 pts); without BTGU slope {b8:.4f}")
    b0 = sum(p * q for p, q in zip(x, y)) / sum(p * p for p in x)
    print(f"OLS through origin slope = {b0:.4f}")

    # Fig. 5 vector geometry from the PDF (points; see extract_fig5.py), read-from-figure
    X0, X12 = 79.761, 273.803          # x = 0 and x = 12 grid lines
    Y0, Y10 = 170.351, 72.832          # y = 0 and y = 10 grid lines
    sx, sy = (X12 - X0) / 12, (Y0 - Y10) / 10
    line = (79.761, 164.685, 273.803, 73.373)
    lx0, ly0 = (line[0] - X0) / sx, (Y0 - line[1]) / sy
    lx1, ly1 = (line[2] - X0) / sx, (Y0 - line[3]) / sy
    slope = (ly1 - ly0) / (lx1 - lx0)
    print(f"red line in Fig. 5: y = {slope:.4f} x + {ly0 - slope*lx0:.4f} (x from {lx0:.2f} to {lx1:.2f})")
    stars = [(98.236, 153.491, 102.414, 157.265), (79.761, 164.281, 83.94, 168.055),
             (106.327, 119.635, 110.505, 123.412), (79.895, 162.393, 84.074, 166.167),
             (93.92, 166.844, 98.099, 170.618), (263.016, 78.361, 267.197, 82.138),
             (88.794, 155.11, 92.975, 158.887), (78.817, 165.223, 82.996, 169.0),
             (85.963, 167.111, 90.142, 170.888)]
    pts = []
    for x0, y0, x1, y1 in stars:
        R = (y1 - y0) / (1 + 0.809017)   # five-point star: top vertex at -R, lower vertices at +R cos36
        cx, cy = (x0 + x1) / 2, y0 + R
        pts.append(((cx - X0) / sx, (Y0 - cy) / sy))
    pts.sort()
    tab = sorted(zip(x, y))
    for (fx, fy), (tx, ty) in zip(pts, tab):
        print(f"  figure star ({fx:5.2f},{fy:5.2f})  table ({tx:5.2f},{ty:5.2f})  diff ({fx-tx:+.2f},{fy-ty:+.2f})")
    fxv, fyv = [p[0] for p in pts], [p[1] for p in pts]
    fb, fa = ols(fxv, fyv)
    print(f"OLS on digitised stars: slope {fb:.4f} intercept {fa:.4f}; r {pearson(fxv, fyv):.4f}")

    print("\n== 5. Table 1 spans vs R period 1993-2012 ==")
    for k in order:
        print(f"  {k}: GNSS {TABLE1[k]}  (TG R: 1993-2012, Liu et al. 2015)")
    overlap = [k for k in order if int(TABLE1[k][:4]) <= 2012]
    print("stations whose GNSS span starts by 2012:", overlap)

    print("\n== negative controls (error injection) ==")
    T2 = parse(TABLE3)
    T2["BLHT"]["R"] += F("0.1")
    assert eq5(T2, quiet=True)[0] == ["BLHT"]
    print("R(BLHT)+0.1 -> Eq.(5) check flags BLHT: OK")
    gm = gaps(T, nw=NW + ["BLKO"], edge=[k for k in EDGE if k != "BLKO"])
    assert gm["R"][2] != g["R"][2]
    print(f"move BLKO to NW -> R gap {r2(gm['R'][2])} (was {r2(g['R'][2])}): OK")
    rng = random.Random(1)
    rs = []
    for _ in range(2000):
        yy = y[:]
        rng.shuffle(yy)
        rs.append(pearson(x, yy))
    rs.sort()
    print(f"shuffled |A-S|: median r {rs[1000]:.3f}, 95th pct {rs[1900]:.3f}, max {rs[-1]:.3f}")
    T3 = parse(TABLE3)
    T3["BTGU"]["sA"] = F("2.74")
    _, be = eq5(T3, quiet=True)
    assert not [e for e in be if e[0] == "BTGU"]
    print("sA(BTGU) set to 2.74 -> quadrature mismatch disappears: OK")
    print("  sigma_R needed for printed 2.73 with sigma_U 1.33:", round(sqrt(2.73**2 - 1.33**2), 4),
          "; sigma_U needed with sigma_R 2.4:", round(sqrt(2.73**2 - 2.4**2), 4))

if __name__ == "__main__":
    main()
