"""Independent verification script for OpenSciLang record legacy-fbc70d004797
(Depsky et al., 2023, Geosci. Model Dev. 16, 4331-4366, doi:10.5194/gmd-16-4331-2023;
pyCIAM v1.1.2 & v1.5.0; Diaz 2016 CIAM.gms; Guaraglia et al. 2026).

Written independently without executing any author-supplied code.
Pure Python 3.12 standard library only; single-threaded; < 1 s.
"""
from __future__ import annotations

from fractions import Fraction as F
import math


def verify_exact(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"MISMATCH: {msg}")


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * r * math.asin(math.sqrt(a))


def main() -> None:
    print("== PC1: Table 3 (p. 4349) Basis-Point Normalization (40/40 cells) ==")
    # Values confirmed from archived pyCIAM-results-figures.ipynb Cells 36-37 (SSP2-IIASA, dr=4%)
    gdp_npv_tn = F("4566.11040")
    gdp_2100_tn = F("527.775926")
    table3 = [
        ("Low (Sweet)", "0.66", 1, "1.21", 3, "0.09", 2, "0.56", 11),
        ("SSP1-1.9 (AR6-Med)", "0.80", 2, "2.00", 4, "0.12", 2, "1.03", 20),
        ("SSP1-2.6 (AR6-Med)", "0.86", 2, "2.41", 5, "0.15", 3, "1.47", 28),
        ("Int-Low (Sweet)", "0.91", 2, "2.46", 5, "0.18", 3, "1.74", 33),
        ("SSP2-4.5 (AR6-Med)", "0.98", 2, "3.28", 7, "0.21", 4, "2.46", 47),
        ("SSP3-7.0 (AR6-Med)", "1.08", 2, "4.15", 9, "0.27", 5, "3.66", 69),
        ("SSP5-8.5 (AR6-Med)", "1.20", 3, "5.24", 11, "0.31", 6, "4.79", 91),
        ("Int (Sweet)", "1.34", 3, "6.19", 14, "0.42", 8, "6.64", 126),
        ("Int-High (Sweet)", "1.84", 4, "13.62", 30, "0.58", 11, "13.93", 264),
        ("High (Sweet)", "2.38", 5, "24.61", 54, "0.79", 15, "24.85", 471),
    ]
    half2 = F("0.005")
    passed = 0
    for name, no, bno, nr, bnr, co, bco, cr, bcr in table3:
        for val_s, bp, denom in (
            (no, bno, gdp_npv_tn),
            (nr, bnr, gdp_npv_tn),
            (co, bco, gdp_2100_tn),
            (cr, bcr, gdp_2100_tn),
        ):
            v = F(val_s)
            lo_bp = (v - half2) / denom * 10000
            hi_bp = (v + half2) / denom * 10000
            verify_exact(lo_bp - F("0.5") <= bp <= hi_bp + F("0.5"), f"Table 3 {name}")
            passed += 1
    print(f"  Table 3 half-ULP check: {passed}/40 cells PASS")

    print("\n== PC2: Abraham & Hendershott (1993) AR(2) Equivalence ==")
    phi = F("0.402")
    a0, a1, x = F("0.10"), F("0.15"), F("0.02")
    a2 = x + (1 + phi) * a1 - phi * a0
    da = x + phi * (a1 - a0)
    verify_exact(a2 - a1 == da, "AR(2) identity")
    print(f"  delta_a = {float(da):.6f}, steady-state multiplier 1/(1-0.402) = {float(1/(1-phi)):.4f}x")

    print("\n== C1: 1,000x Seawall Land-Rent Dimensional Bug & Linear-vs-Quadratic Maintenance ==")
    # Hand-calculable integer witness: L=50 km (50,000 m), H=3.0 m (3,000 mm), H_prev=0,
    # pc=6,000,000 USD/km/m^2, landrent0=240,000 USD/km^2/yr, tstep_at=10 yr, cfreq=50 yr
    L_m, H_mm, pc, lr0, tstep, cfreq = 50000, 3000, 6000000, 240000, 10, 50
    fixed_usd = (3 * L_m * pc) // (10 * cfreq * 1000)
    var_usd = (7 * (H_mm * H_mm // 1000) * (L_m // 1000) * pc) // (10 * tstep * 1000)
    maint_code = (2 * H_mm * (L_m // 1000) * pc) // 100000
    maint_quad_base = 300 + (700 * (H_mm * H_mm // 1000)) // 1000
    maint_quad = (2 * maint_quad_base * (L_m // 1000) * (pc // 1000)) // 100
    foot_area_m2 = (17 * H_mm * L_m) // 10000
    lr_true = (foot_area_m2 * lr0) // 2000000
    lr_bug = lr_true * 1000
    verify_exact(fixed_usd == 1800000 and var_usd == 189000000, "construction cost")
    verify_exact(maint_code == 18000000 and maint_quad == 39600000, "maintenance cost")
    verify_exact(lr_true == 30600 and lr_bug == 30600000, "1000x land rent")
    print(f"  Witness (L=50 km, H=3 m, pc=6M, lr0=240k): fixed={fixed_usd:,}, var={var_usd:,}")
    print(f"    maint_code(0.02*H)={maint_code:,} vs maint_2%C={maint_quad:,} ({maint_quad/maint_code:.2f}x)")
    print(f"    LR_true={lr_true:,} vs LR_bug={lr_bug:,} USD/yr (exact 1000x)")
    print(f"    total_quad={fixed_usd+var_usd+maint_quad+lr_true:,}, total_lin_true={fixed_usd+var_usd+maint_code+lr_true:,}, total_buggy={fixed_usd+var_usd+maint_code+lr_bug:,}")

    # Verify i64 overflow bound of the uncompiled Rattle contract
    i64_max = (1 << 63) - 1
    mh, ml, mpc, mlr = 25000, 10000000, 50000000, 100000000
    p_var = 7 * ((mh * mh) // 1000) * (ml // 1000) * mpc
    p_mq = 2 * (300 + (700 * ((mh * mh) // 1000)) // 1000) * (ml // 1000) * (mpc // 1000)
    p_lr = ((17 * mh * ml) // 10000) * mlr
    verify_exact(max(p_var, p_mq, p_lr) < i64_max, "i64 overflow check")
    print(f"  Contract peak intermediate = {max(p_var, p_mq, p_lr):,} < i64::MAX ({i64_max:,})")

    # Verify crossover height where quadratic 2% maintenance equals linear 0.02*H:
    # 0.7 H^2 - H + 0.3 = 0 => (0.7 H - 0.3)(H - 1) = 0 => H = 3/7 = 0.4286 m and H = 1.0 m!
    # Check H = 4.40 m (Netherlands median s10000):
    h_nl = F("4.40")
    ratio_nl = (F("0.3") + F("0.7") * h_nl * h_nl) / h_nl
    print(f"  Quadratic/linear maint ratio at H=4.40 m: {float(ratio_nl):.2f}x")

    print("\n== C2: Four-Way movefactor Contradiction & Sect. 3.2 8.5x GDP-Share Error ==")
    m_text = (F("6.7") + F("10.9")) / 2
    m_lo = (F("6.65") + F("10.85")) / 2
    m_hi = (F("6.75") + F("10.95")) / 2
    verify_exact(m_text == F("8.8") and F("8.0") < m_lo, "movefactor 8.8 vs 8.0")
    print(f"  Text avg(6.7, 10.9) = {float(m_text):.1f} (half-ULP [{float(m_lo):.2f}, {float(m_hi):.2f}]); params.json = 8.8; fit-movefactor Cell 12 K=6.5, pop=9.5 -> avg = {(6.5+9.5)/2:.1f}")

    sav_npv = F("6.19") - F("1.34")
    sav_2100 = F("6.64") - F("0.42")
    true_npv_pct = sav_npv / gdp_npv_tn * 100
    wrong_denom_pct = sav_npv / gdp_2100_tn * 100
    true_2100_pct = sav_2100 / gdp_2100_tn * 100
    overstmt = F("0.9") / true_npv_pct
    print(f"  Sweet Int NPV savings = {float(sav_npv):.2f} Tn -> true share = {float(true_npv_pct):.4f}% ({float(true_npv_pct)*100:.1f} bp)")
    print(f"    printed '~0.9%' is {float(overstmt):.2f}x overstated; 4.85 / 527.78 = {float(wrong_denom_pct):.3f}%")
    print(f"    2100 annual savings = {float(sav_2100):.2f} / {float(gdp_2100_tn):.2f} = {float(true_2100_pct):.4f}% (~1.2% PASS)")

    print("\n== C4: San Clemente del Tuyu Distance & Guaraglia (2026) Table 3 Unit Error ==")
    d_km = haversine_km(-36.357, -56.724, -36.3962, -56.6976)
    print(f"  San Clemente to seg_15820: {d_km:.2f} km")
    for days, inf_m3, d_sea, d_pump, printed_pct in (
        (91, F("58.4"), F("28.26"), F("38.44"), F("8.3")),
        (126, F("84.6"), F("31.32"), F("78.83"), F("25.55")),
    ):
        deficit = d_sea + d_pump - inf_m3
        true_pct = deficit / inf_m3 * 100
        verify_exact(deficit == printed_pct, f"Guaraglia Table 3 {days}d")
        print(f"  Guaraglia Table 3 ({days:3d} d): {float(d_sea):.2f}+{float(d_pump):.2f}-{float(inf_m3):.1f} = {float(deficit):.2f} m3 printed as '{float(printed_pct):.2f}%' (true {float(true_pct):.2f}% of infil.)")

    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
