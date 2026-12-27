"""Independent recheck of verify-4-tapado against Robson et al., The Cryosphere 16, 647-665 (2022).

Usage: python -I check_tapado.py tc-16-647-2022.pdf
PDF: https://tc.copernicus.org/articles/16/647/2022/tc-16-647-2022.pdf  (needs PyMuPDF)
All arithmetic is exact (fractions); quantities in hundredths of m/a and m3/a.
"""
import re
import sys
from fractions import Fraction as F

import pymupdf

sys.stdout.reconfigure(encoding="utf-8")
PM = r"\s*±\s*"
NUM = r"[−-]?\d+(?:\.\d+)?"


def n(s):
    return F(s.replace("−", "-"))


def read_tables(path):
    d = pymupdf.open(path)
    pages = {i + 1: d[i].get_text() for i in range(len(d))}
    # journal page = pdf page + 646
    p42 = [p for p, t in pages.items() if "860±60kgm−3" in re.sub(r"\s", "", t)]
    t3p = [p for p, t in pages.items() if "Table 3. Areas for the clean ice" in t][0]
    t4p = [p for p, t in pages.items() if "Table 4. Summary of total glacier" in t][0]
    t3 = pages[t3p]
    t3 = t3[t3.find("Table 3."):]
    t3 = re.sub(r"\s+", " ", t3)
    areas = {}
    for yr in ("1956", "1978", "2000", "2012", "2015", "2020"):
        m = re.search(yr + r" (" + NUM + PM + NUM + r") (" + NUM + PM + NUM + r") (" + NUM + PM + NUM + r") (" + NUM + PM + NUM + r")", t3)
        vals = [n(re.split(PM, g)[0]) for g in m.groups()]
        areas[yr] = dict(clean=vals[0], debris=vals[1], rock=vals[2], total=vals[3])
    t4 = re.sub(r"\s+", " ", pages[t4p])
    t4 = t4[t4.find("Table 4."):]
    rows = []
    for per in ("1956–1978", "1978–2000", "2000–2012", "2012–2015", "2015–2020", "1956–2020"):
        pat = per + "".join(r" (" + NUM + r")" + PM + r"(" + NUM + r")" for _ in range(5))
        m = re.search(pat, t4)
        g = [n(x) for x in m.groups()]
        rows.append(dict(period=per, h=-g[0], s=g[1], b=-g[2], sb=g[3], hc=-g[4], sc=g[5],
                         bc=-g[6], sbc=g[7], v=-g[8], u=g[9]))
    return p42, t3p, t4p, areas, rows


# verify-4 inputs: (h,s,b,hc,bc) in 1/100 m/a, (v,u) in m3/a
V4 = [(5, 9, 4, 16, 14, 61928, 111471), (5, 46, 3, 41, 35, 55245, 508257),
      (21, 18, 17, 23, 19, 214387, 183760), (64, 11, 54, 121, 103, 617680, 106164),
      (38, 8, 32, 43, 37, 351891, 74082), (8, 5, 11, 20, 15, 74082, 46301)]
V4_AREAS = [(1.238560, 1.238567), (1.104900, 1.104907), (1.020890, 1.020889),
            (0.965125, 0.965127), (0.926029, 0.926025), (0.926025, 0.926020)]
V4_RHO = [(636.4, 1000.0), (454.5, 777.8), (767.4, 853.7), (829.5, 858.3), (818.2, 866.7), (1235.3, 1533.3)]
END = ["1978", "2000", "2012", "2015", "2020", "2020"]
START = ["1956", "1978", "2000", "2012", "2015", "1956"]


def as_int(r):
    return (int(r["h"] * 100), int(r["s"] * 100), int(r["b"] * 100), int(r["hc"] * 100),
            int(r["bc"] * 100), int(r["v"]), int(r["u"]))


def area_checks(rows, areas, target="clean", tag=""):
    ok = True
    for r, rep, e, st in zip(rows, V4_AREAS, END, START):
        h, s, v, u = r["h"], r["s"], r["v"], r["u"]
        A1, A2 = v / h, u / s                      # m2
        L = max((v - F(1, 2)) / h, (u - F(1, 2)) / s)
        R = min((v + F(1, 2)) / h, (u + F(1, 2)) / s)
        tgt = areas[e][target] * 10**6
        inside = L <= R and abs(L - tgt) <= 5000 and abs(R - tgt) <= 5000
        match = abs(round(float(A1) / 1e6, 6) - rep[0]) < 1e-9 and abs(round(float(A2) / 1e6, 6) - rep[1]) < 1e-9
        hmax = (v + F(1, 2)) / (h - F(1, 200))
        excl_total = hmax < (areas[e]["total"] - F(1, 200)) * 10**6
        dev_tot = 100 * (1 - A1 / (areas[e]["total"] * 10**6))
        print(f"{tag}{r['period']}: v/h={float(A1)/1e6:.6f} u/s={float(A2)/1e6:.6f} km2 | v4 match {match} | "
              f"intersect [{float(L):.2f}, {float(R):.2f}] width {float(R-L):.2f} m2 | within ±0.005 of {target} "
              f"{areas[e][target]}: {inside} | h±0.005 max {float(hmax)/1e6:.4f} km2 < total−0.005 ({areas[e]['total']}): "
              f"{excl_total} | below end total by {float(dev_tot):.1f}%")
        ok &= inside and (match or tag != "")
        if r["period"] == "1956–2020":
            mean_tot = (areas["1956"]["total"] + areas["2020"]["total"]) / 2 * 10**6
            print(f"   full period: below mean of start/end totals {float(mean_tot)/1e6:.3f} km2 by {float(100*(1-A1/mean_tot)):.1f}%;"
                  f" interval exact = [{L}, {R}]")
    return ok


def rho_checks(rows, rho_lit=(860, 60)):
    ok = True
    for r, rep in zip(rows, V4_RHO):
        out = []
        for hh, bb in ((r["h"], r["b"]), (r["hc"], r["bc"])):
            lo = 1000 * (bb - F(1, 200)) / (hh + F(1, 200))
            hi = 1000 * (bb + F(1, 200)) / (hh - F(1, 200))
            out.append((float(lo), float(hi), float(1000 * bb / hh)))
        m = abs(round(out[0][0], 1) - rep[0]) < 1e-9 and abs(round(out[0][1], 1) - rep[1]) < 1e-9
        ok &= m
        print(f"{r['period']}: total rho [{out[0][0]:.1f}, {out[0][1]:.1f}] centre {out[0][2]:.1f} | v4 match {m} | "
              f"clean rho [{out[1][0]:.1f}, {out[1][1]:.1f}] | 860 allowed (total, clean): "
              f"{out[0][0] <= 860 <= out[0][1]}, {out[1][0] <= 860 <= out[1][1]} | overlaps 800-920: "
              f"{out[0][1] >= 800 and out[0][0] <= 920}")
    return ok


def main():
    p42, t3p, t4p, areas, rows = read_tables(sys.argv[1])
    print("PDF pages with '860 ± 60 kg m−3':", p42, "-> journal pages", [p + 646 for p in p42])
    print("Table 3 on PDF p.", t3p, "(journal", t3p + 646, ") ; Table 4 on PDF p.", t4p, "(journal", t4p + 646, ")")
    for y, a in areas.items():
        print("  T3", y, {k: float(v) for k, v in a.items()})
    for r in rows:
        print("  T4", r["period"], {k: (float(v) if not isinstance(v, str) else v) for k, v in r.items() if k != "period"})
    same = [as_int(r) for r in rows] == V4
    print("Table 4 readings == verify-4 inputs:", same)
    print("\n--- areas (target: end-date clean ice) ---")
    ok_a = area_checks(rows, areas)
    print("\n--- densities (h, b each ±0.005) ---")
    ok_r = rho_checks(rows)
    print("\npositive control 1956–1978: 0.05*0.86 =", 0.05 * 0.86, "-> printed b", float(rows[0]["b"]))
    print("full period b predicted with 860:", float(rows[5]["h"] * F(86, 100)), "vs printed", float(rows[5]["b"]))

    print("\n--- negative controls ---")
    bad = [dict(r) for r in rows]
    bad[5]["v"] = F(740082)
    A = bad[5]["v"] / bad[5]["h"] / 10**6
    print(f"(i) v=−740082 for 1956–2020: v/h = {float(A):.6f} km2; any Table 3 area within 0.005? "
          f"{any(abs(A - x) <= F(1,200) for a in areas.values() for x in a.values())}")
    print("(ii) target = end-date total area instead of clean ice:")
    ok_neg = area_checks(rows, areas, target="total", tag="   [neg] ")
    print("   [neg] all rows matched total area:", ok_neg, "(expect False)")
    pred = rows[5]["h"] * F(86, 100)
    print("(iii) 1956–2020 with rho=860: b =", float(pred), "rounds to", round(float(pred), 2), "!= printed 0.11:",
          round(float(pred), 2) != float(rows[5]["b"]))
    print("\nALL CRITERIA PASS:", bool(same and ok_a and ok_r))


if __name__ == "__main__":
    main()
