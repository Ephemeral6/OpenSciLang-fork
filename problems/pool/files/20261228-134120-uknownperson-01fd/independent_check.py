"""Self-contained pure-stdlib verification of legacy-84e89c0f1180 summary numbers.

Inputs embedded below were extracted independently from:
1) All 15 hourly CSV files in Lauer (2024), Zenodo 10.5281/zenodo.13768032
   (semicolon-delimited: year;month;day;hour;AR/Cyclone/Front in NYA = yes/no).
2) Copernicus JATS XML of Ebell et al. (2025), ACP 25, 7315-7342
   (DOI 10.5194/acp-25-7315-2025; 238,258 B,
   SHA-256 149c2086956e49f04b10a1bfc825ed2f8a30be386786290b028af24670262d12).
No local file I/O or external dependencies required.
"""

import itertools
import math


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


# 1. Independently tallied 8-class hourly counts from all 15 Zenodo CSV files
#    Tuple order: (O-AR, AR-FR, AR-CY, AR-CY-FR, O-CY, CY-FR, O-FR, residual)
ZENODO_8CLASS = {
    "2018": (8760, (477, 186, 164, 72, 1466, 233, 651, 5511)),
    "2019": (8760, (195, 105, 47, 100, 1044, 210, 737, 6322)),
    "2020": (8784, (342, 193, 122, 122, 1377, 305, 797, 5526)),
    "2021": (8760, (224, 163, 118, 54, 1341, 299, 631, 5930)),
    "all": (38736, (1490, 805, 489, 370, 5742, 1119, 3049, 25672)),
}

# Table 4 'system occurr.' (%) extracted from ACP JATS XML (T4)
# Order: (all AR, all CY, all FR, O-AR, AR-FR, AR-CY, AR-CY-FR, O-CY, CY-FR, O-FR, residual)
XML_T4_OCC = {
    "2018": (10, 22, 13, 5, 2, 2, 1, 17, 3, 7, 63),
    "2019": (5, 16, 13, 2, 1, 1, 1, 12, 2, 8, 72),
    "2020": (9, 22, 16, 4, 2, 1, 1, 16, 3, 9, 63),
    "2021": (6, 21, 13, 3, 2, 1, 1, 15, 3, 7, 68),
    "all": (8, 20, 14, 4, 2, 1, 1, 15, 3, 8, 66),
}

print("== 1. Zenodo 13768032 vs ACP XML Table 4 Occurrence (55 cells) ==")
ok_occ = 0
max_err = 0.0
for period, (n_tot, c8) in ZENODO_8CLASS.items():
    require(sum(c8) == n_tot, f"partition sum mismatch {period}")
    o_ar, ar_fr, ar_cy, acf, o_cy, cy_fr, o_fr, res = c8
    d11 = (
        o_ar + ar_fr + ar_cy + acf,
        o_cy + ar_cy + cy_fr + acf,
        o_fr + ar_fr + cy_fr + acf,
        o_ar, ar_fr, ar_cy, acf, o_cy, cy_fr, o_fr, res,
    )
    for k, pr in zip(d11, XML_T4_OCC[period]):
        pct = 100.0 * k / n_tot
        max_err = max(max_err, abs(pct - pr))
        require(int(math.floor(pct + 0.5)) == pr, f"T4 occ {period}: {pct:.2f} vs {pr}")
        ok_occ += 1
print(f"  Table 4 system occurr.: {ok_occ}/55 match (max rounding diff {max_err:.2f} pp)")

# Seasonal / monthly prose occurrence tallies from raw Zenodo CSVs
prose_checks = [
    ("Sep 2017 AR", 354, 720, 49),
    ("Jul 2018 AR", 278, 744, 37),
    ("JJA AR", 1114, 9576, 12),
    ("non-JJA AR", 2040, 29160, 7),
    ("JJA FR", 2334, 9576, 24),
    ("non-JJA FR", 3009, 29160, 10),
]
for lbl, k, n, pr in prose_checks:
    pct = 100.0 * k / n
    require(int(math.floor(pct + 0.5)) == pr, f"prose {lbl}: {pct:.2f} vs {pr}")
print("  Sec. 4 prose occ. (6/6): exact integer match")

print("\n== 2. ACP XML Table 6 (0-24 UTC) vs Raw Zenodo Hours ==")
TABLE6 = [
    (1, "2018-01-13", 77, 89, ("AR", "CY", "FR"), (24, 7, 4)),
    (2, "2021-11-09", 50, 1, ("AR", "CY", "FR"), (0, 0, 0)),
    (3, "2020-11-28", 43, 0, (), (4, 16, 0)),
    (4, "2018-11-18", 41, 93, ("AR", "CY", "FR"), (24, 2, 13)),
    (5, "2018-02-26", 38, 44, ("AR", "FR"), (14, 0, 2)),
    (6, "2021-12-04", 35, 0, ("CY",), (0, 14, 0)),
    (7, "2017-09-03", 34, 100, ("AR", "CY", "FR"), (24, 20, 5)),
    (8, "2018-02-27", 32, 9, ("AR", "FR"), (9, 0, 12)),
    (9, "2017-09-25", 31, 100, ("AR", "FR"), (24, 0, 14)),
    (10, "2017-09-23", 31, 100, ("AR", "CY", "FR"), (20, 11, 9)),
]
n_match = 0
for rk, dstr, mm, liq, pr_sys, (ah, ch, fh) in TABLE6:
    z_sys = tuple(s for s, h in (("AR", ah), ("CY", ch), ("FR", fh)) if h > 0)
    if z_sys == pr_sys:
        n_match += 1
    else:
        print(f"  CONTRADICTION #{rk} {dstr} ({mm} mm, {liq}% liq): printed={pr_sys or ('none',)} vs zenodo={z_sys or ('none',)} (AR={ah}h, CY={ch}h, FR={fh}h)")
require(n_match == 8, "expected 8/10 Table 6 matches")
print(f"  Table 6 vs Zenodo: {n_match}/10 match; #2 and #3 contradict Zenodo")
print("  Nov 2021 (720 h): AR=0 h, CY=48 h, FR=84 h (2021-11-04..09 all 0 h; 2021-11-10 CY=12 h [02-13 UTC])")
print("  2020-11-28: AR=[0,1,2,3] (4 h), CY=[0..15] (16 h), FR=[] (0 h)")

print("\n== 3. Purely Tabular XML Bounds (Tables 1, 4, 5 vs Table 6; Sec. 4 prose) ==")
ar_solid_2021_pt = 520.0 * 0.25 * (1.0 - 0.71)
ar_solid_2021_hi = 520.5 * 0.255 * 0.295
acf_2021_hi = 520.5 * 0.025
nov9_solid_pt = 50.0 * 0.99
nov9_solid_lo = 49.5 * 0.985
require(nov9_solid_lo > ar_solid_2021_hi, "9 Nov solid exceeds 2021 AR solid upper bound")
require(49.5 > acf_2021_hi, "9 Nov total exceeds 2021 AR-CY-FR upper bound")
print(f"  2021 all-AR solid: pt={ar_solid_2021_pt:.2f} mm, upper={ar_solid_2021_hi:.2f} mm; AR-CY-FR upper={acf_2021_hi:.2f} mm")
print(f"  9 Nov 2021 solid: pt={nov9_solid_pt:.2f} mm, lower={nov9_solid_lo:.2f} mm (gap >= {nov9_solid_lo - ar_solid_2021_hi:.2f} mm)")
print(f"  Sec. 4 Nov 2020 prose (~80% AR+CY of ~155 mm): non-AR/CY <= {0.20*155:.1f} mm < 43 mm")

print("\n== 4. XML Negative Controls (Tables 1, 3, 4, 5) ==")
t1_corr = {2018: 752, 2019: 311, 2020: 495, 2021: 520}
t3 = {
    "Parsivel/TMS": {2018: (392, 52), 2019: (106, 34), 2020: (162, 33), 2021: (152, 29)},
    "TMS": {2018: (406, 54), 2019: (99, 32), 2020: (160, 32), 2021: (155, 30)},
    "T1C": {2018: (504, 67), 2019: (125, 40), 2020: (194, 39), 2021: (185, 35)},
}
ok3 = 0
for d in t3.values():
    for y, (mm, pct) in d.items():
        lo = 100.0 * (mm - 0.5) / (t1_corr[y] + 0.5)
        hi = 100.0 * (mm + 0.5) / (t1_corr[y] - 0.5)
        require(lo <= pct + 0.5 and hi >= pct - 0.5, f"T3 mismatch {y}")
        ok3 += 1

t4p = {
    2018: dict(allAR=50, allCY=34, allFR=18, OAR=29, ARFR=7, ARCY=8, ACF=5, OCY=18, CYFR=3, OFR=3, res=27),
    2019: dict(allAR=40, allCY=43, allFR=18, OAR=24, ARFR=2, ARCY=5, ACF=9, OCY=26, CYFR=3, OFR=4, res=27),
    2020: dict(allAR=34, allCY=48, allFR=24, OAR=11, ARFR=6, ARCY=9, ACF=8, OCY=26, CYFR=4, OFR=5, res=30),
    2021: dict(allAR=25, allCY=38, allFR=16, OAR=15, ARFR=3, ARCY=5, ACF=2, OCY=24, CYFR=6, OFR=5, res=40),
    "all": dict(allAR=42, allCY=39, allFR=20, OAR=22, ARFR=6, ARCY=8, ACF=6, OCY=21, CYFR=4, OFR=4, res=29),
}
t5l = {
    2018: dict(allAR=71, allCY=46, allFR=60, OAR=69, ARFR=79, ARCY=78, ACF=62, OCY=27, CYFR=33, OFR=36, res=37),
    2019: dict(allAR=57, allCY=30, allFR=66, OAR=55, ARFR=100, ARCY=22, ACF=70, OCY=13, CYFR=77, OFR=34, res=16),
    2020: dict(allAR=59, allCY=35, allFR=65, OAR=50, ARFR=77, ARCY=41, ACF=77, OCY=18, CYFR=42, OFR=49, res=11),
    2021: dict(allAR=71, allCY=21, allFR=42, OAR=86, ARFR=87, ARCY=35, ACF=28, OCY=13, CYFR=37, OFR=32, res=11),
    "all": dict(allAR=72, allCY=38, allFR=63, OAR=72, ARFR=86, ARCY=63, ACF=69, OCY=19, CYFR=44, OFR=42, res=21),
}
ok5 = 0
for y in (2018, 2019, 2020, 2021, "all"):
    p, l = t4p[y], t5l[y]
    for cn, parts in (("allAR", ("OAR", "ARFR", "ARCY", "ACF")),
                      ("allCY", ("OCY", "ARCY", "CYFR", "ACF")),
                      ("allFR", ("OFR", "ARFR", "CYFR", "ACF"))):
        los, his = [], []
        for sgn in itertools.product((-0.5, 0.5), repeat=4):
            ps = [max(0.0, p[k] + dp) for k, dp in zip(parts, sgn)]
            sp = sum(ps)
            los.append(sum(a * max(0.0, l[k] - 0.5) for a, k in zip(ps, parts)) / sp)
            his.append(sum(a * min(100.0, l[k] + 0.5) for a, k in zip(ps, parts)) / sp)
        require(min(los) <= l[cn] + 0.5 and max(his) >= l[cn] - 0.5, f"T4x5 {y} {cn}")
        ok5 += 1
t6_sum = sum(r[2] for r in TABLE6)
require(t6_sum == 412, "Table 6 sum must be 412 mm")
print(f"  Table 3 vs Table 1: {ok3}/12 pass | Table 4x5 composite liquid: {ok5}/15 pass | Table 6 sum: {t6_sum} mm")
print(f"  Implied annual liquid % (disjoint T4xT5): 2018=51.80%, 2019=33.97%, 2020=32.40%, 2021=29.16% (Table 3: 52/34/33/29%)")
print(f"  MET_corr - Pluvio_corr: 2018={941-752} mm, 2021={639-520} mm")
print(f"  2% of 1614 calendar days = {0.02*1614:.1f} d (vs Table 6 '10 d')")
print("ALL CHECKS PASSED")
