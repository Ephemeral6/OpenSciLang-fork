"""Independent verification of ACP 24, 3093-3114 (2024) CRE/rCRE sign audit.

Source: A. S. Ademakinwa et al., Atmos. Chem. Phys., 24, 3093-3114, 2024,
DOI: 10.5194/acp-24-3093-2024 (official Copernicus XML and Figs. 9, A2, B1).

Checks:
1. Symbolic (sympy) and exact rational invariance of Eq. (1):
   rCRE = (1 - CRE_1D / CRE_3D) * 100 under global and per-component sign flips.
2. Symbolic bound: if CRE_1D >= 0 and CRE_3D > 0, then rCRE <= 100%;
   pixel-digitized values from Figs. 9 and A2 for 27 June low-sun abs exceed 100%.
3. Exact Fraction checks of Table 3 closure (including parenthesized
   successful-only columns), incident fluxes vs cos(SZA), delta F1/F2 vs text
   (including 18 August SZA 5 deg delta F1_dn = 6.91 vs printed 6.81), low-sun
   reflection/transmission directions, back-solved domain-mean equivalent
   F_cld - F_clr, and Table 2 pixel counts/percentages.

Single-threaded execution; no external files or local paths required.
"""

from fractions import Fraction as F
import math
import sympy as sp

T3_ALL = {
    ("27Jun", 5): {
        "1Dstar": (F("215.44"), F("918.97"), F("228.56")),
        "3D": (F("215.93"), F("918.79"), F("228.23")),
        "1D": (F("225.37"), F("910.76"), F("226.82")),
    },
    ("27Jun", 60): {
        "1Dstar": (F("134.22"), F("419.60"), F("130.25")),
        "3D": (F("137.87"), F("414.36"), F("131.82")),
        "1D": (F("133.04"), F("420.97"), F("130.11")),
    },
    ("18Aug", 5): {
        "1Dstar": (F("315.16"), F("805.34"), F("242.36")),
        "3D": (F("308.68"), F("812.25"), F("241.95")),
        "1D": (F("355.26"), F("770.21"), F("237.36")),
    },
    ("18Aug", 60): {
        "1Dstar": (F("209.74"), F("342.50"), F("131.74")),
        "3D": (F("218.62"), F("326.53"), F("138.86")),
        "1D": (F("211.54"), F("341.92"), F("130.55")),
    },
}

T3_SUCC = {
    ("27Jun", 5): {
        "1Dstar": (F("213.94"), F("920.68"), F("228.37")),
        "1D": (F("223.52"), F("912.88"), F("226.60")),
    },
    ("27Jun", 60): {
        "1Dstar": (F("111.21"), F("441.77"), F("131.13")),
        "1D": (F("112.01"), F("441.34"), F("130.79")),
    },
    ("18Aug", 5): {
        "1Dstar": (F("316.82"), F("803.59"), F("242.48")),
        "1D": (F("357.12"), F("768.26"), F("237.46")),
    },
    ("18Aug", 60): {
        "1Dstar": (F("174.40"), F("378.46"), F("131.20")),
        "1D": (F("171.59"), F("382.68"), F("129.76")),
    },
}

INC = {5: F("1363"), 60: F("684.1")}
CHANS = ("up", "dn", "abs")


def rcre(c1, c3):
    return (1 - c1 / c3) * 100


def verify_algebra():
    print("== 1. Symbolic Eq. (1) Sign-Flip Invariance & Magnitude Bound ==")
    c1, c3 = sp.symbols("c1 c3", real=True, nonzero=True)
    s = sp.symbols("s", nonzero=True)
    expr = (1 - c1 / c3) * 100
    assert sp.simplify(expr.subs({c1: -c1, c3: -c3}) - expr) == 0
    assert sp.simplify(expr.subs({c1: s * c1, c3: s * c3}) - expr) == 0
    print("  rCRE(-c1, -c3) - rCRE(c1, c3) = 0 (exact symbolic identity)")
    print("  rCRE(s*c1, s*c3) - rCRE(c1, c3) = 0 for any nonzero scale s")

    # Non-negative magnitude bound: CRE_1D >= 0, CRE_3D > 0 => rCRE <= 100
    p1 = sp.symbols("p1", nonnegative=True)
    p3 = sp.symbols("p3", positive=True)
    assert sp.simplify(100 - (1 - p1 / p3) * 100 - 100 * p1 / p3) == 0
    print("  Magnitude bound: 100 - rCRE(p1, p3) = 100*p1/p3 >= 0 for p1>=0, p3>0")

    # Pixel-digitized bar heights from official ACP PNGs (acp-24-3093-2024-f09.png, f11.png)
    # Positive controls vs XML text values in Fig. 9a/b:
    print("\n== 2. Digitized Fig. 9 & Fig. A2 Bar Heights vs Ratio CRE1D/CRE3D ==")
    controls = [
        ("Fig.9a 27Jun SZA5 F1D up ", -18.62, -19.0),
        ("Fig.9a 18Aug SZA5 F1D up ", -32.23, -32.48),
        ("Fig.9b 27Jun SZA5 F1D dn ", -14.09, -14.5),
        ("Fig.9b 18Aug SZA5 F1D dn ", -25.10, -25.10),
        ("Fig.9b 18Aug SZA5 F1D* dn", -3.72, -4.12),
    ]
    for lbl, dig, txt in controls:
        assert abs(dig - txt) < 0.6
        print(f"  control {lbl}: digitized={dig:+.2f}%, text={txt:+.2f}% (diff={dig-txt:+.2f}%)")

    low_sun_digitized = [
        ("Fig.9a  27Jun SZA60 F1D  up ", 9.55),
        ("Fig.9a  27Jun SZA60 F1D* up ", 7.61),
        ("Fig.9a  18Aug SZA60 F1D  up ", 5.34),
        ("Fig.9a  18Aug SZA60 F1D* up ", 6.32),
        ("Fig.9b  27Jun SZA60 F1D  dn ", 13.44),
        ("Fig.9b  27Jun SZA60 F1D* dn ", 10.85),
        ("Fig.9b  18Aug SZA60 F1D  dn ", 10.85),
        ("Fig.9b  18Aug SZA60 F1D* dn ", 11.17),
        ("Fig.9c  27Jun SZA60 F1D  abs", 584.9),
        ("Fig.9c  27Jun SZA60 F1D* abs", 534.7),
        ("Fig.9c  18Aug SZA60 F1D  abs", 80.3),
        ("Fig.9c  18Aug SZA60 F1D* abs", 67.8),
        ("Fig.A2a 27Jun SZA60 F1D  up ", 52.6),
        ("Fig.A2a 27Jun SZA60 F1D* up ", 54.2),
        ("Fig.A2a 18Aug SZA60 F1D  up ", 35.2),
        ("Fig.A2a 18Aug SZA60 F1D* up ", 33.0),
        ("Fig.A2b 27Jun SZA60 F1D  dn ", 54.7),
        ("Fig.A2b 27Jun SZA60 F1D* dn ", 55.2),
        ("Fig.A2b 18Aug SZA60 F1D  dn ", 39.4),
        ("Fig.A2b 18Aug SZA60 F1D* dn ", 36.2),
        ("Fig.A2c 27Jun SZA60 F1D  abs", 352.9),
        ("Fig.A2c 27Jun SZA60 F1D* abs", 237.0),
        ("Fig.A2c 18Aug SZA60 F1D  abs", 88.2),
        ("Fig.A2c 18Aug SZA60 F1D* abs", 73.1),
    ]
    for lbl, r_pct in low_sun_digitized:
        ratio = 1.0 - r_pct / 100.0
        flag = "OPPOSITE SIGN (excludes magnitude-only)" if ratio < 0 else "same sign"
        print(f"  {lbl}: rCRE={r_pct:+6.1f}%, CRE1D/CRE3D={ratio:+.3f} [{flag}]")


def verify_table3():
    print("\n== 3. Table 3 Exact Fraction Checks ==")
    cos_ratio = math.cos(math.radians(60)) / math.cos(math.radians(5))
    inc_ratio = float(INC[60] / INC[5])
    print(f"  INC ratio 684.1/1363 = {inc_ratio:.6f} vs cos60/cos5 = {cos_ratio:.6f}")

    res_all = []
    for (case, sza), d in T3_ALL.items():
        for run, vals in d.items():
            r = sum(vals) - INC[sza]
            res_all.append(r)
            print(f"  ALL  {case} SZA{sza:2d} {run:6s}: sum={float(sum(vals)):7.2f}, resid={float(r):+.2f}")
    print(f"  ALL closure residual range: {float(min(res_all)):+.2f} .. {float(max(res_all)):+.2f} W m^-2")

    res_succ = []
    for (case, sza), d in T3_SUCC.items():
        for run, vals in d.items():
            r = sum(vals) - INC[sza]
            res_succ.append(r)
    print(
        f"  SUCC-ONLY (8 cols) closure residual range: "
        f"{float(min(res_succ)):+.2f} .. {float(max(res_succ)):+.2f} W m^-2"
    )

    print("\n  Delta F1 = F3D - F1D*, Delta F2 = F3D - F1D:")
    for case, sza in T3_ALL:
        d = T3_ALL[(case, sza)]
        for j, ch in enumerate(CHANS):
            df1 = d["3D"][j] - d["1Dstar"][j]
            df2 = d["3D"][j] - d["1D"][j]
            print(f"    {case} SZA{sza:2d} {ch:3s}: dF1={float(df1):+7.2f}, dF2={float(df2):+7.2f}")

    df1_18aug_dn = T3_ALL[("18Aug", 5)]["3D"][1] - T3_ALL[("18Aug", 5)]["1Dstar"][1]
    assert df1_18aug_dn == F("6.91")
    print(f"  Discrepancy confirmed: 18Aug SZA5 dF1_dn = {float(df1_18aug_dn):.2f} vs body text 6.81 W m^-2")

    # Check text differences explicitly
    assert T3_ALL[("27Jun", 5)]["1D"][0] - T3_ALL[("27Jun", 5)]["1Dstar"][0] == F("9.93")
    assert T3_ALL[("18Aug", 5)]["1D"][0] - T3_ALL[("18Aug", 5)]["1Dstar"][0] == F("40.10")
    assert T3_ALL[("27Jun", 5)]["1Dstar"][1] - T3_ALL[("27Jun", 5)]["1D"][1] == F("8.21")
    assert T3_ALL[("18Aug", 5)]["1Dstar"][1] - T3_ALL[("18Aug", 5)]["1D"][1] == F("35.13")
    print("  All four SZA5 F1D vs F1D* text differences (9.93, 40.1, 8.21, 35.13) exact match.")

    print("\n  Low-sun reflection/transmission directions (F_1D - F_3D):")
    for case in ("27Jun", "18Aug"):
        d = T3_ALL[(case, 60)]
        for run in ("1Dstar", "1D"):
            du = float(d[run][0] - d["3D"][0])
            dd = float(d[run][1] - d["3D"][1])
            assert du < 0 and dd > 0
            print(f"    {case} SZA60 {run:6s}: up={du:+.2f}, dn={dd:+.2f}")

    print("\n  Back-solved domain-mean equivalent delta_F / (rCRE/100) [sign only]:")
    rc_high = {
        ("27Jun", "up"): (F("0.97"), F("-19.0")),
        ("27Jun", "dn"): (F("0.33"), F("-14.5")),
        ("27Jun", "abs"): (F("-6.05"), F("25.64")),
        ("18Aug", "up"): (None, F("-32.48")),
        ("18Aug", "dn"): (F("-4.12"), F("-25.10")),
        ("18Aug", "abs"): (F("-1.73"), F("19.09")),
    }
    for (case, ch), (r1, r2) in rc_high.items():
        j = CHANS.index(ch)
        d = T3_ALL[(case, 5)]
        df1 = d["3D"][j] - d["1Dstar"][j]
        df2 = d["3D"][j] - d["1D"][j]
        b = df2 / (r2 / 100)
        if r1 is None:
            implied_r1 = df1 / b * 100
            print(f"    {case} {ch:3s}: via F1D={float(b):+8.2f}; implied rCRE(F1D*)={float(implied_r1):+.2f}% (text: less than 5%)")
        else:
            a = df1 / (r1 / 100)
            rel = float(abs(a - b) / abs(b)) * 100
            print(f"    {case} {ch:3s}: via F1D*={float(a):+8.2f}, via F1D={float(b):+8.2f}, rel_diff={rel:.2f}%")
    print(f"    18Aug dn via F1D* if text 6.81 used: {float(F('6.81') / (F('-4.12')/100)):+8.2f}")

    # Low-sun 27 June abs using digitized bar heights
    df1_ls = T3_ALL[("27Jun", 60)]["3D"][2] - T3_ALL[("27Jun", 60)]["1Dstar"][2]
    df2_ls = T3_ALL[("27Jun", 60)]["3D"][2] - T3_ALL[("27Jun", 60)]["1D"][2]
    print(
        f"    27Jun SZA60 abs (digitized 534.7% / 584.9%): "
        f"via F1D*={float(df1_ls)/5.347:+.3f}, via F1D={float(df2_ls)/5.849:+.3f} W m^-2 (tiny!)"
    )


def verify_table2():
    print("\n== 4. Table 2 Exact Count & Percentage Checks ==")
    rows = [
        ("27Jun", 5, 3670, (85, 365, 63), 509, 4179),
        ("27Jun", 60, 2100, (97, 1035, 947), 2079, 4179),
        ("18Aug", 5, 2344, (46, 29, 22), 97, 2441),
        ("18Aug", 60, 1368, (339, 178, 556), 1073, 2441),
    ]
    for case, sza, ok, cats, fail, tot in rows:
        assert ok + fail == tot
        status = "MATCH" if sum(cats) == fail else f"MISMATCH ({sum(cats)} != {fail})"
        print(f"  {case} SZA{sza:2d}: ok+fail={ok+fail}/{tot}, sum(cats)={sum(cats)} vs printed fail={fail} [{status}]")

    pcts = [
        (509, 4179, "12.17"),
        (2100, 4179, "50.16"),
        (2079, 4179, "49.74"),
        (63, 4179, "1.41"),
        (59, 4179, "1.41"),
        (2344, 2441, "96.02"),
        (339, 2441, "13.88"),
        (556, 2441, "22.77"),
        (29, 2441, "1.188"),
        (1035, 4179, "24.77"),
        (1073, 2441, "43.96"),
    ]
    for n, t, printed in pcts:
        x = F(100 * n, t)
        tr = math.floor(float(x) * 100) / 100
        rd = round(float(x), 2)
        print(f"  {n:4d}/{t}: exact={float(x):7.4f}%, trunc2={tr:5.2f}%, round2={rd:5.2f}%, printed={printed}%")


if __name__ == "__main__":
    verify_algebra()
    verify_table3()
    verify_table2()
