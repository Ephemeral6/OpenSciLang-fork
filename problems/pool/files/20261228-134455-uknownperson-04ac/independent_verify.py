"""Independent stdlib-only verification of numerical claims in legacy-95bb45e73b0b.

Re-derives formula defects, Table 1 consistency & cross-region statistics,
Figs. 5-7 scatter controls (values transcribed directly from published PDF),
station-count weighting & convex-combination bounds, and regional trend/mean
arithmetic from H. Hao et al., Earth Syst. Sci. Data 16, 3233-3260 (2024),
https://doi.org/10.5194/essd-16-3233-2024 (CC BY 4.0).
No third-party or author scripts are imported or executed.
"""

from fractions import Fraction
import math


def check(cond, label):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {label}")


def main():
    print("== 1. Formula & specification defects (ESSD 16:3233-3260, XML & PDF) ==")
    # Eq. (2): VISD = VIS / (0.26 + 0.4285 * log(100 - RH))
    d10 = lambda rh: 0.26 + 0.4285 * math.log10(100.0 - rh)
    dln = lambda rh: 0.26 + 0.4285 * math.log(100.0 - rh)

    d10_30 = d10(30.0)
    r10_30 = 1.0 / d10_30
    jump_30_pct = (r10_30 - 1.0) * 100.0
    rh_star_10 = 100.0 - 10.0 ** ((1.0 - 0.26) / 0.4285)
    rh_pole_10 = 100.0 - 10.0 ** (-0.26 / 0.4285)

    dln_30 = dln(30.0)
    dln_8999 = dln(89.99)
    rh_star_ln = 100.0 - math.exp((1.0 - 0.26) / 0.4285)

    check(d10_30 > 1.05 and abs(jump_30_pct + 4.82) < 0.01, "Eq.(2) log10 jump at RH=30%")
    check(46.67 < rh_star_10 < 46.68, "Eq.(2) log10 crossing RH*")
    check(dln_30 > 2.08 and dln_8999 > 1.24 and rh_star_ln > 94.37, "Eq.(2) ln > 1 on [30%, 90%)")
    print(f"Eq.(2) log10: D(30%)={d10_30:.6f}, VISD/VIS={r10_30:.6f} ({jump_30_pct:+.2f}%), "
          f"D=1 at RH={rh_star_10:.4f}%, pole={rh_pole_10:.4f}%")
    print(f"Eq.(2) ln   : D(30%)={dln_30:.6f} (VISD/VIS={1/dln_30:.4f}), "
          f"D(89.99%)={dln_8999:.6f} (VISD/VIS={1/dln_8999:.4f}), D=1 at RH={rh_star_ln:.4f}%")

    # Eqs. (4) & (10): fixed R_M instead of loop index R_m
    c = [Fraction(1, 10), Fraction(3, 10), Fraction(7, 10)]
    M = len(c)
    lit = [sum(c[m] * (1 if idx == M - 1 else 0) for m in range(M)) for idx in range(M)]
    fix = [sum(c[m] * (1 if idx == m else 0) for m in range(M)) for idx in range(M)]
    check(lit == [Fraction(0), Fraction(0), sum(c)], "Eq.(4)/(10) R_M collapse")
    check(fix == c, "Intended CART leaf indexing")
    print(f"Eq.(4)/(10) R_M bug (M=3, c={[str(x) for x in c]}): "
          f"literal={[str(x) for x in lit]} vs intended={[str(x) for x in fix]}")

    # Sect. 2.4 DT EE inner +- typo
    tau_zero = Fraction(5, 100) / Fraction(15, 100)
    check(tau_zero == Fraction(1, 3), "DT EE minus branch vanishes at AOD=1/3")
    print(f"Sect. 2.4 DT EE 0.05 - 0.15*tau = 0 at tau = {tau_zero} ({float(tau_zero):.4f})")

    # Sect. 2.7.2 ADASYN percentiles: (0%-1%, 2%-98%, 99%)
    print("Sect. 2.7.2 ADASYN bins (0%-1%, 2%-98%, 99%): unallocated (1%,2%), (98%,99%), (99%,100%]")

    print("\n== 2. Table 1 parsed directly from published Copernicus XML (24 rows x 15 numeric cols) ==")
    # (Region, Dataset, Nd, Nm, Ny, Rd, Rm, Ry, RMSEd, RMSEm, RMSEy, MAEd, MAEm, MAEy, EEd, EEm, EEy)
    TABLE1 = [
        ("Eastern Europe",        "AERONET",   21724,   2317,   271, 0.463, 0.493, 0.653, 0.1069, 0.0647, 0.0326, 0.0714, 0.0442, 0.0263, 65.69, 83.77, 97.42),
        ("Eastern Europe",        "TERRA",    661630,  36435,  3278, 0.464, 0.665, 0.790, 0.1095, 0.0471, 0.0214, 0.0726, 0.0286, 0.0122, 66.07, 94.71, 99.18),
        ("Western Europe",        "AERONET",   53043,   6033,   697, 0.445, 0.487, 0.344, 0.1089, 0.0716, 0.0513, 0.0711, 0.0474, 0.0347, 64.40, 79.21, 89.10),
        ("Western Europe",        "TERRA",   1778013, 104620,  9166, 0.467, 0.763, 0.811, 0.1096, 0.0391, 0.0210, 0.0712, 0.0268, 0.0124, 66.99, 95.42, 99.40),
        ("Western North America", "AERONET",   33859,   2948,   334, 0.503, 0.484, 0.509, 0.1465, 0.0949, 0.0566, 0.0747, 0.0597, 0.0419, 63.58, 67.37, 81.14),
        ("Western North America", "TERRA",   1725226,  82734,  7201, 0.542, 0.765, 0.906, 0.1144, 0.0465, 0.0180, 0.0671, 0.0267, 0.0125, 69.48, 94.42, 99.61),
        ("Eastern North America", "AERONET",   47407,   5359,   608, 0.527, 0.526, 0.559, 0.1135, 0.0824, 0.0436, 0.0657, 0.0472, 0.0331, 67.52, 77.78, 87.50),
        ("Eastern North America", "TERRA",   6280277, 359520, 31343, 0.515, 0.799, 0.847, 0.1159, 0.0435, 0.0165, 0.0726, 0.0275, 0.0111, 66.70, 94.94, 99.80),
        ("Central South America", "AERONET",   10911,   1176,   149, 0.740, 0.811, 0.866, 0.1735, 0.1272, 0.1060, 0.1021, 0.0904, 0.0688, 52.40, 47.96, 67.79),
        ("Central South America", "TERRA",    444780,  26362,  2410, 0.545, 0.820, 0.776, 0.1447, 0.0591, 0.0369, 0.0909, 0.0396, 0.0219, 58.48, 89.29, 97.39),
        ("Southern Africa",       "AERONET",    4255,    309,    38, 0.423, 0.480, 0.630, 0.1553, 0.1128, 0.0705, 0.1033, 0.0805, 0.0525, 52.08, 59.55, 78.95),
        ("Southern Africa",       "TERRA",    216239,  11304,  1118, 0.518, 0.821, 0.870, 0.1258, 0.0511, 0.0296, 0.0836, 0.0340, 0.0191, 60.64, 91.70, 98.21),
        ("Australia",             "AERONET",    6426,    516,    63, 0.488, 0.654, 0.363, 0.1094, 0.0827, 0.0725, 0.0711, 0.0620, 0.0563, 59.96, 59.88, 71.43),
        ("Australia",             "TERRA",    284693,  14588,  1286, 0.398, 0.784, 0.831, 0.1091, 0.0363, 0.0188, 0.0666, 0.0261, 0.0143, 67.01, 94.65, 99.38),
        ("Western Africa",        "AERONET",    2205,    205,    34, 0.553, 0.594, 0.762, 0.3180, 0.2873, 0.3357, 0.2082, 0.2029, 0.2587, 37.96, 40.00, 23.53),
        ("Western Africa",        "TERRA",    156392,  10468,  1028, 0.501, 0.769, 0.849, 0.1769, 0.0706, 0.0412, 0.1198, 0.0482, 0.0242, 51.83, 88.01, 97.57),
        ("Southeast Asia",        "AERONET",    4134,    504,    74, 0.405, 0.542, 0.488, 0.2037, 0.1447, 0.1198, 0.1274, 0.0988, 0.0821, 50.17, 56.15, 60.81),
        ("Southeast Asia",        "TERRA",    402465,  27058,  2500, 0.470, 0.753, 0.872, 0.1730, 0.0729, 0.0342, 0.1090, 0.0455, 0.0198, 57.25, 87.01, 97.96),
        ("Eastern China",         "AERONET",    7396,    927,   118, 0.513, 0.551, 0.356, 0.3571, 0.2355, 0.1933, 0.2038, 0.1392, 0.1382, 40.10, 49.84, 50.00),
        ("Eastern China",         "TERRA",    241185,  17324,  1518, 0.523, 0.811, 0.895, 0.1646, 0.0638, 0.0302, 0.1073, 0.0435, 0.0225, 55.77, 88.07, 98.88),
        ("Northeast Asia",        "AERONET",    9979,   1178,   142, 0.569, 0.593, 0.367, 0.4941, 0.3249, 0.2604, 0.2924, 0.2425, 0.2202, 35.17, 29.54, 21.13),
        ("Northeast Asia",        "TERRA",     78823,   5485,   467, 0.553, 0.872, 0.965, 0.1973, 0.0636, 0.0263, 0.1201, 0.0440, 0.0198, 56.48, 87.77, 98.29),
        ("India",                 "AERONET",    2208,    203,    32, 0.521, 0.462, 0.534, 0.2957, 0.3015, 0.3588, 0.2049, 0.2283, 0.2862, 32.11, 24.63, 15.63),
        ("India",                 "TERRA",    179928,   9564,   862, 0.526, 0.815, 0.915, 0.1564, 0.0599, 0.0352, 0.1089, 0.0420, 0.0238, 55.16, 90.43, 98.14),
    ]

    max_q_err_aer = 0.0
    max_q_err_ter = 0.0
    for r in TABLE1:
        for n, rmse, mae, ee in ((r[2], r[8], r[11], r[14]), (r[3], r[9], r[12], r[15]), (r[4], r[10], r[13], r[16])):
            check(mae <= rmse <= math.sqrt(n) * mae, f"Cauchy-Schwarz {r[0]} {r[1]}")
            err = abs(round(100.0 * round(ee / 100.0 * n) / n, 2) - ee)
            if r[1] == "AERONET":
                max_q_err_aer = max(max_q_err_aer, err)
            else:
                max_q_err_ter = max(max_q_err_ter, err)
    check(max_q_err_aer <= 0.01 + 1e-12 and max_q_err_ter == 0.0, "Table 1 quantization control")
    print(f"Control: 72/72 cells pass MAE<=RMSE<=sqrt(N)*MAE; k/N max err AERONET={max_q_err_aer:.2f} pp, TERRA={max_q_err_ter:.2f} pp")

    reg = {}
    for r in TABLE1:
        reg.setdefault(r[0], {})[r[1]] = r

    euna = ["Eastern Europe", "Western Europe", "Western North America", "Eastern North America"]
    max_aer_n = max(reg[g]["AERONET"][2] for g in euna)
    max_ter_n = max(reg[g]["TERRA"][2] for g in euna)
    sum_eu_aer = reg["Eastern Europe"]["AERONET"][2] + reg["Western Europe"]["AERONET"][2]
    sum_na_aer = reg["Western North America"]["AERONET"][2] + reg["Eastern North America"]["AERONET"][2]
    sum_eu_ter = reg["Eastern Europe"]["TERRA"][2] + reg["Western Europe"]["TERRA"][2]
    sum_na_ter = reg["Western North America"]["TERRA"][2] + reg["Eastern North America"]["TERRA"][2]
    check(max_aer_n < 100_000 and max_ter_n < 10_000_000, "EU/NA daily N bounds")
    print(f"EU/NA daily N: max AERONET={max_aer_n:,} (EU sum={sum_eu_aer:,}, NA sum={sum_na_aer:,}); "
          f"max TERRA={max_ter_n:,} (EU sum={sum_eu_ter:,}, NA sum={sum_na_ter:,})")

    csa_group = ["Central South America", "Southern Africa", "Australia"]
    csa_n_sum = sum(reg[g]["TERRA"][2] for g in csa_group)
    csa_d = [reg[g]["TERRA"][8] for g in csa_group]
    csa_m = [reg[g]["TERRA"][9] for g in csa_group]
    print(f"CSA/SA/AU TERRA daily N sum={csa_n_sum:,}, daily RMSE={csa_d}, monthly RMSE={csa_m}, ratio_mean={sum(csa_d)/sum(csa_m):.2f}x")

    ter_ee = [r[14] for r in TABLE1 if r[1] == "TERRA"]
    hi_mae = [reg[g]["AERONET"][11] for g in ["Western Africa", "Southeast Asia", "Eastern China", "Northeast Asia", "India"]]
    print(f"Daily TERRA EE range: [{min(ter_ee):.2f}%, {max(ter_ee):.2f}%] (text: 55%-67%)")
    print(f"High-AOD daily AERONET MAE range: [{min(hi_mae):.4f}, {max(hi_mae):.4f}] (text: 0.11-0.36)")

    nonmono_r = [g for g in reg if not (reg[g]["AERONET"][5] <= reg[g]["AERONET"][6] <= reg[g]["AERONET"][7])]
    ee_drop = [g for g in reg if reg[g]["AERONET"][15] < reg[g]["AERONET"][14] or reg[g]["AERONET"][16] < reg[g]["AERONET"][14]]
    rmse_worsen = [g for g in reg if reg[g]["AERONET"][10] > reg[g]["AERONET"][8] or reg[g]["AERONET"][10] > reg[g]["AERONET"][9]]
    check(len(nonmono_r) == 8 and len(ee_drop) == 5 and len(rmse_worsen) == 2, "AERONET aggregation counts")
    print(f"AERONET non-monotonic R: {len(nonmono_r)}/12 = {nonmono_r}")
    print(f"AERONET EE drops:        {len(ee_drop)}/12 = {ee_drop}")
    print(f"AERONET RMSE worsens:    {len(rmse_worsen)}/12 = {rmse_worsen}")

    for g in ("India", "Northeast Asia", "Western Africa", "Eastern China"):
        ra, rt = reg[g]["AERONET"], reg[g]["TERRA"]
        print(f"  {g:15s}: yearly RMSE AERONET={ra[10]:.4f} / TERRA={rt[10]:.4f} = {ra[10]/rt[10]:.2f}x | "
              f"EE={ra[16]:.2f}% vs {rt[16]:.2f}%")

    print("\n== 3. Figs. 6-7 checks (transcribed directly from PDF pp. 13-14) ==")
    # Fig. 6 (visible panels on PDF p. 13) + Fig. 7 (PDF p. 14)
    PANELS = [
        ("Fig6a", 15962757, 84.12, 10.03, 5.85),
        ("Fig6b", 17145578, 64.76, 19.74, 15.50),
        ("Fig6c",   270240, 57.87, 27.60, 14.53),
        ("Fig6d",     5166, 46.48, 35.04, 18.48),
        ("Fig6e",   889693, 98.34,  1.27,  0.39),
        ("Fig6f",   973027, 93.25,  4.07,  2.68),
        ("Fig6g",    28297, 65.77, 23.06, 11.17),
        ("Fig6h",      686, 54.96, 30.90, 14.14),
        ("Fig6i",    82170, 99.82,  0.14,  0.04),
        ("Fig6j",    88634, 99.20,  0.57,  0.23),
        ("Fig6k",     3373, 73.79, 15.45, 10.76),
        ("Fig6l",      109, 61.47, 23.85, 14.68),
        ("Fig7a",      686, 54.96, 30.90, 14.14),
        ("Fig7b",      770, 65.06, 23.12, 11.82),
        ("Fig7c",    28297, 65.77, 23.06, 11.17),
        ("Fig7d",    33118, 74.03, 20.80,  5.17),
    ]
    for tag, n, eqp, gtp, ltp in PANELS:
        check(abs((eqp + gtp + ltp) - 100.0) < 1e-9, f"{tag} pct sum")
        check(round(eqp / 100 * n) + round(gtp / 100 * n) + round(ltp / 100 * n) == n, f"{tag} integer sum")
    print(f"Control: all {len(PANELS)} panels in Figs. 6-7 sum to 100.00% with 0 integer residual")
    mae_drop = (0.097 - 0.073) / 0.097 * 100.0
    rmse_drop = (0.147 - 0.131) / 0.147 * 100.0
    ee_gain = 65.06 - 54.96
    print(f"Pre-2000 monthly MERRA-2 (Fig.7b) vs VIS_AOD (Fig.7a): "
          f"MAE -{mae_drop:.1f}%, RMSE -{rmse_drop:.1f}%, EE +{ee_gain:.2f} pp")

    print("\n== 4. Station weighting, convex-combination impossibility, & trends (Figs. 10-14, XML) ==")
    w_nh = Fraction(4532, 5032)
    w_sh = Fraction(500, 5032)
    check(w_nh + w_sh == 1, "weights sum to 1")
    trends = [
        ("Annual", -0.0029, -0.0030, -0.0021),
        ("DJF",    -0.0038, -0.0044, +0.0022),
        ("MAM",    +0.0010, +0.0016, -0.0044),
        ("JJA",    -0.0027, -0.0024, -0.0064),
        ("SON",    -0.0055, -0.0064, +0.0033),
    ]
    max_resid = 0.0
    for s, g, nh, sh in trends:
        pred = float(w_nh) * nh + float(w_sh) * sh
        resid = abs(pred - g)
        max_resid = max(max_resid, resid)
        print(f"  {s:6s}: w_NH*NH + w_SH*SH = {pred:+.5f} vs Fig.10 {g:+.4f} (resid={resid:.5f})")
    check(max_resid <= 0.00011, "station weighting reproduces Fig. 10")
    concl_g = float(w_nh) * 0.0030 + float(w_sh) * (-0.0021)
    check(-0.0029 < min(0.0030, -0.0021), "convex hull violation")
    print(f"Conclusions NH=+0.0030/10a: station-weighted={concl_g:+.5f} (opposite sign), "
          f"global -0.0029 < min(+0.0030, -0.0021) (impossible for any w in [0,1])")

    # 4-season trend / mean cross-checks
    sea_text = (-0.0018 + 0.0330 + 0.0008 + 0.0006) / 4.0
    sea_f14 = (-0.0018 + 0.0033 + 0.0008 + 0.0006) / 4.0
    ee_trend_4s = (-0.0096 - 0.0029 - 0.0059 - 0.0083) / 4.0
    csa_trend_4s = (-0.0031 - 0.0100 - 0.0150 - 0.0021) / 4.0
    sh_4s = (0.184 + 0.164 + 0.152 + 0.188) / 4.0
    print(f"SH 4-season mean: {sh_4s:.4f} (Abs 0.175, Sect.3.4/Concl 0.174, Fig.11 ~0.172)")
    print(f"Southeast Asia 4-season trend avg: text(0.0330)={sea_text:+.5f} ({sea_text/0.0007:.1f}x) "
          f"vs Fig.14(0.0033)={sea_f14:+.5f} (annual +0.0007)")
    print(f"Eastern Europe 4-season trend avg: {ee_trend_4s:+.5f} (Fig.13 -0.0067; Abs -0.0096 = DJF, "
          f"{(-0.0096/-0.0067 - 1)*100:+.1f}%)")
    print(f"Central SA 4-season trend avg:     {csa_trend_4s:+.5f} (Fig.13 -0.0075; Concl -0.0062, "
          f"{(-0.0062/-0.0075 - 1)*100:+.1f}%)")
    print(f"Conclusions SH ranking 'MAM (0.14) > JJA (0.152)': [0.135,0.145) < [0.1515,0.1525) (false)")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
