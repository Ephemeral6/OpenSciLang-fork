#!/usr/bin/env python3
"""Independent verification script for pool/legacy-bac4b15aad4d.

Checks:
  [A] Eq. (1) dimensional / mass-balance derivation in SI units using exact Fractions and Decimal.
  [B] Table internal arithmetic for the 137 transcribed period rows (from original.json),
      comparing fixed tolerance 0.05 m3/ha vs closed-interval rounding-bound test
      [r - eps_r, r + eps_r] * d intersects [s - eps_s, s + eps_s].
      Explicitly identifies the row(s) where the two criteria disagree.
  [C] p.186 text 3-year monthly averages vs arithmetic mean of the 3 printed monthly daily means.
  [D] Unit conversion 1 m3/ha = 0.1 mm across seasonal totals.
  [E] Scaled integer contract bounds (cm3/ha) and overflow/domain controls for u32 vs u64.
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import re

getcontext().prec = 50


def parse_dec_frac(s: str) -> Fraction:
    return Fraction(s.strip().replace(",", "."))


def parse_dec(s: str) -> Decimal:
    return Decimal(s.strip().replace(",", "."))


def half_ulp_frac(s: str) -> Fraction:
    norm = s.strip().replace(",", ".")
    if "." in norm:
        k = len(norm.split(".", 1)[1])
    else:
        k = 0
    return Fraction(1, 2 * (10 ** k))


# Exact transcription of Table T embedded in pool/legacy-bac4b15aad4d/original.json
# (rows: [(rate_str, days_int, period_sum_str)], printed_month_days, printed_month_sum_str, printed_month_mean_str)
TABLE_DATA = {
    ("I", 2013): {
        "Mar": ([("20,0", 16, "320"), ("26,0", 11, "292,6")], 30, "612,6", "22,7"),
        "Apr": ([("26,65", 8, "213,2"), ("26,65", 17, "453,05"), ("30,0", 5, "150")], 30, "816,25", "282"),
        "May": ([("30", 7, "210"), ("34,9", 24, "837,6")], 31, "1047,6", "33,8"),
        "Jun": ([("40,82", 13, "734,76"), ("47,15", 12, "565,8")], 30, "1300,16", "41,9"),
        "Jul": ([("47,15", 6, "282,9"), ("58,86", 15, "882,9"), ("47,37", 19, "743,7")], 31, "1909,5", "61,6"),
        "Aug": ([("47,37", 6, "284,22"), ("43,4", 17, "737,8"), ("22,5", 3, "740")], 31, "1762", "56,8"),
        "_season": (183, "74448,1", "40,7"),
    },
    ("II", 2013): {
        "Mar": ([("20,0", 16, "320"), ("26,0", 11, "292,6")], 27, "612,6", "22,7"),
        "Apr": ([("26,6", 8, "212,2"), ("24,9", 16, "398,4"), ("8,27", 6, "49,44")], 30, "660,64", "22,0"),
        "May": ([("8,27", 9, "74,43"), ("9,35", 11, "102,85"), ("5,2", 11, "57,2")], 31, "834,48", "7,6"),
        "Jun": ([("1,6", 10, "160"), ("10,92", 13, "141,96"), ("11,04", 7, "77,28")], 30, "379,24", "12,6"),
        "Jul": ([("11,04", 8, "88,32"), ("25,58", 14, "358,12"), ("46,73", 9, "420,57")], 31, "867,01", "28,0"),
        "Aug": ([("46,73", 12, "560,76"), ("26,67", 19, "506,73")], 31, "1067,49", "34,14"),
        "_season": (181, "3821,45", "21,16"),
    },
    ("III", 2013): {
        "Mar": ([("20,0", 16, "320"), ("28,6", 11, "314,6")], 27, "634,6", "23,5"),
        "Apr": ([("28,6", 8, "228,8"), ("23,6", 11, "377,6"), ("9,55", 6, "57,3")], 30, "663,7", "22,10"),
        "May": ([("9,55", 9, "85,95"), ("9,8", 12, "117,6"), ("5,72", 10, "57,2")], 31, "260,75", "8,4"),
        "Jun": ([("1,45", 10, "145"), ("9,47", 15, "142,05"), ("12,63", 5, "63,15")], 30, "350,2", "11,7"),
        "Jul": ([("12,63", 9, "113,67"), ("8,11", 12, "97,32"), ("6,0", 10, "60")], 31, "271", "8,7"),
        "Aug": ([("6,0", 10, "60"), ("7,0", 10, "70"), ("4,65", 11, "50,93")], 31, "180,93", "5,8"),
        "_season": (180, "2452,2", "13,4"),
    },
    ("I", 2014): {
        "Mar": ([("19,93", 16, "318,88")], None, "318,88", "15,93"),
        "Apr": ([("18,9", 12, "226,8"), ("71,2", 7, "498,4"), ("40,0", 11, "440")], 30, "1165,2", "38,84"),
        "May": ([("40,0", 7, "280"), ("56,93", 16, "910,9"), ("40,39", 8, "325,12")], 31, "1514,02", "48,8"),
        "Jun": ([("40,39", 10, "400,39"), ("55,0", 14, "770"), ("36,16", 6, "216,96")], 30, "1387,35", "46,3"),
        "Jul": ([("36,16", 9, "325,44"), ("50,0", 15, "750"), ("55,9", 7, "391,3")], 31, "1466,74", "47,3"),
        "Aug": ([("55,9", 13, "726,7"), ("45,9", 15, "688,5"), ("48,0", 3, "144")], 31, "1359,2", "50,3"),
        "_season": (177, "7411,4", "41,9"),
    },
    ("II", 2014): {
        "Mar": ([("19,93", 16, "318,88")], None, "318,88", "19,93"),
        "Apr": ([("10,18", 12, "122,16"), ("24,78", 18, "446,2")], 30, "568,4", "18,9"),
        "May": ([("7,0", 10, "70"), ("4,21", 15, "63,15"), ("3,19", 6, "19,14")], 31, "152,29", "4,9"),
        "Jun": ([("3,15", 10, "319"), ("12,0", 10, "120"), ("9,9", 10, "99")], 30, "538", "17,9"),
        "Jul": ([("11,92", 12, "143,04"), ("39,2", 19, "744,80")], 31, "887,84", "28,6"),
        "Aug": ([("39,5", 12, "474"), ("30,3", 19, "576")], 31, "1050", "33,9"),
        "_season": (169, "3515,41", "20,8"),
    },
    ("III", 2014): {
        "Mar": ([("19,93", 16, "318,88")], None, "318,88", "19,93"),
        "Apr": ([("10,18", 12, "122,16"), ("61,3", 7, "427,21"), ("12,95", 11, "142,45")], 30, "691,82", "23,1"),
        "May": ([("7,08", 10, "70,8"), ("4,88", 15, "73,2"), ("3,19", 6, "19,14")], 31, "163,14", "5,3"),
        "Jun": ([("3,19", 10, "319"), ("12,0", 10, "120"), ("9,9", 10, "99")], 30, "250,9", "8,4"),
        "Jul": ([("12", 12, "144"), ("15,58", 8, "124,64"), ("12,10", 11, "133,1")], 31, "401,74", "13,0"),
        "Aug": ([("6,6", 10, "66"), ("4,8", 10, "48"), ("2,8", 11, "28")], 31, "142", "4,6"),
        "_season": (169, "1968,6", "18,4"),
    },
    ("I", 2015): {
        "Mar": ([("20,55", 14, "287,7")], None, "287,7", "20,55"),
        "Apr": ([("20,55", 7, "143,85"), ("17,69", 16, "283,04"), ("37,90", 7, "265,3")], 30, "692,19", "23,1"),
        "May": ([("37,90", 18, "682,2"), ("57,33", 13, "745,29")], 31, "1427,49", "46,0"),
        "Jun": ([("48,96", 16, "783,36"), ("66,13", 14, "925,82")], 30, "1709,18", "57,0"),
        "Jul": ([("47,6", 15, "714"), ("24,90", 16, "398,4")], 31, "1112,4", "35,9"),
        "Aug": ([("24,90", 14, "348,6"), ("42,0", 17, "714")], 31, "1062,6", "34,3"),
        "_season": (None, "6291,56", None),
    },
    ("II", 2015): {
        "Mar": ([("20,55", 14, "287,7")], None, "287,7", "20,55"),
        "Apr": ([("20,55", 7, "143,85"), ("18,69", 16, "283,04"), ("25,2", 7, "176,4")], 30, "603,3", "20,1"),
        "May": ([("5,88", 10, "588"), ("26,44", 10, "264,4"), ("6,48", 11, "76,78")], 31, "929,18", "30"),
        "Jun": ([("5,76", 10, "57,6"), ("9,92", 10, "99,2"), ("9,92", 10, "99,2")], 30, "256", "8,5"),
        "Jul": ([("9,92", 10, "99,2"), ("20,2", 10, "202"), ("14,4", 10, "144")], 30, "445,2", "14,8"),
        "Aug": ([("17,9", 10, "179"), ("19,2", 10, "192"), ("26,6", 11, "292,6")], 31, "663,6", "21,4"),
        "_season": (None, "3185,0", None),
    },
    ("III", 2015): {
        "Mar": ([("20,55", 14, "287,7")], None, "287,7", "20,55"),
        "Apr": ([("20,55", 7, "143,85"), ("17,69", 16, "283,04"), ("25,2", 7, "176,4")], 30, "603,3", "20,1"),
        "May": ([("5,88", 10, "58.8"), ("2,64", 10, "26,4"), ("9,27", 11, "101,97")], 31, "187,17", "6,0"),
        "Jun": ([("6,08", 10, "60,8"), ("9,92", 10, "99,2"), ("16,0", 10, "160")], 30, "320", "10,7"),
        "Jul": ([("9,92", 10, "99,2"), ("8,68", 10, "86,8"), ("9,02", 11, "99,22")], 31, "285,22", "9,2"),
        "Aug": ([("1,90", 10, "190"), ("4,48", 10, "44,8"), ("4,4", 11, "48,4")], 31, "112,7", "3,6"),
        "_season": (None, "1795,6", None),
    },
}

CAL_DAYS = {"Mar": 31, "Apr": 30, "May": 31, "Jun": 30, "Jul": 31, "Aug": 31}


def eq1_si_m3_per_ha(h_m: Fraction, alpha_t_m3: Fraction, beta_pct: Fraction, beta_f_pct: Fraction) -> Fraction:
    """First-principles SI mass balance over 1 ha (10,000 m^2), dry soil mass, water density 1000 kg/m^3."""
    if h_m <= 0 or alpha_t_m3 <= 0:
        raise ValueError("h and alpha must be positive")
    if not (0 < beta_pct <= 100 and 0 <= beta_f_pct <= 100):
        raise ValueError("percentages must lie in (0,100] / [0,100]")
    if beta_f_pct > beta_pct:
        raise ValueError("no moisture deficit (beta_f > beta)")
    area_m2 = Fraction(10_000)
    dry_soil_kg = area_m2 * h_m * (alpha_t_m3 * 1000)
    water_mass_kg = dry_soil_kg * (beta_pct - beta_f_pct) / 100
    return water_mass_kg / 1000  # rho_w = 1000 kg/m^3


def eq1_formula(h_m: Fraction, alpha_t_m3: Fraction, beta_pct: Fraction, beta_f_pct: Fraction) -> Fraction:
    return 100 * h_m * alpha_t_m3 * (beta_pct - beta_f_pct)


def run_checks() -> None:
    print("[A] Independent SI mass-balance verification of Eq. (1)")
    h, a, b = Fraction(1), Fraction(14, 10), Fraction(25)
    bf = Fraction(3, 4) * b
    m_si = eq1_si_m3_per_ha(h, a, b, bf)
    m_eq = eq1_formula(h, a, b, bf)
    assert m_si == m_eq == Fraction(875)
    # Verify exact algebraic identity across a rational grid
    grid_ok = True
    for hi in (1, 5, 10, 20, 50):
        for ai in (10, 12, 14, 18, 27):
            for bi in (1, 15, 25, 40, 100):
                for dbi in (0, 1, bi // 2, bi):
                    hv, av, bv, bfv = Fraction(hi, 10), Fraction(ai, 10), Fraction(bi), Fraction(bi - dbi)
                    if eq1_si_m3_per_ha(hv, av, bv, bfv) != eq1_formula(hv, av, bv, bfv):
                        grid_ok = False
    print(f"  pos_control: h=1m, alpha=1.4 t/m3, beta=25%, beta_f=18.75% -> {m_si} m3/ha = {float(m_si/10):.1f} mm (matches formula: {m_si==m_eq})")
    print(f"  grid_identity_100_h_alpha_dbeta: {grid_ok} (5x5x5x4 = 500 points)")
    # Unit error negative control: decimal fraction instead of percent
    m_dec_err = eq1_formula(h, a, b / 100, bf / 100)
    print(f"  neg_control_fraction_not_percent: {m_dec_err} m3/ha (ratio = {m_eq / m_dec_err}x smaller)")
    # Domain rejection checks
    neg_cases = [
        (Fraction(0), a, b, bf),
        (h, Fraction(-1), b, bf),
        (h, a, Fraction(20), Fraction(22)),
        (h, a, Fraction(120), Fraction(90)),
    ]
    rejected = 0
    for args in neg_cases:
        try:
            eq1_si_m3_per_ha(*args)
            raise AssertionError(f"Should reject {args}")
        except ValueError:
            rejected += 1
    print(f"  domain_rejections: {rejected}/4 passed")

    print("\n[B] Table internal arithmetic across 137 transcribed period rows")
    tol = Fraction(1, 20)  # 0.05
    n_rows = 0
    bad_fixed = 0
    bad_interval = 0
    disagreements = []
    bad_msum = 0
    bad_days = 0
    bad_mean = 0
    overflows = []
    season_checks = []
    # Also check Decimal cross-check of 2013 I month sums
    i2013_dec_sum = Decimal("0")
    i2013_frac_sum = Fraction(0)

    for key, months in TABLE_DATA.items():
        season_sum = Fraction(0)
        season_dsum = 0
        for mon, rec in months.items():
            if mon == "_season":
                continue
            rows, ndays, msum_s, mmean_s = rec
            msum = parse_dec_frac(msum_s)
            mmean = parse_dec_frac(mmean_s)
            s_acc = Fraction(0)
            d_acc = 0
            for r_s, d, ps_s in rows:
                n_rows += 1
                r = parse_dec_frac(r_s)
                ps = parse_dec_frac(ps_s)
                er = half_ulp_frac(r_s)
                ep = half_ulp_frac(ps_s)
                # Closed interval overlap check: [(r-er)*d, (r+er)*d] vs [ps-ep, ps+ep]
                lo1, hi1 = (r - er) * d, (r + er) * d
                lo2, hi2 = ps - ep, ps + ep
                overlaps = not (hi1 < lo2 or hi2 < lo1)
                diff = abs(r * d - ps)
                f_bad = diff > tol
                i_bad = not overlaps
                if f_bad:
                    bad_fixed += 1
                if i_bad:
                    bad_interval += 1
                if f_bad != i_bad:
                    disagreements.append((key, mon, r_s, d, ps_s, float(diff), float(d * er + ep), f_bad, i_bad))
                s_acc += ps
                d_acc += d
            if d_acc > CAL_DAYS[mon]:
                overflows.append((key, mon, d_acc, CAL_DAYS[mon]))
            if abs(s_acc - msum) > tol:
                bad_msum += 1
            if ndays is not None and d_acc != ndays:
                bad_days += 1
            denom = ndays if ndays is not None else d_acc
            if abs(msum / denom - mmean) > Fraction(1, 10):
                bad_mean += 1
            season_sum += msum
            season_dsum += d_acc
            if key == ("I", 2013):
                i2013_dec_sum += parse_dec(msum_s)
                i2013_frac_sum += msum
        sd, st_s, sm_s = months["_season"]
        st = parse_dec_frac(st_s)
        ok_s = abs(season_sum - st) <= tol
        season_checks.append((key, season_sum, st_s, ok_s, season_dsum, sd, sm_s))

    print(f"  total_rows={n_rows}, fixed_tol_0.05_violations={bad_fixed}, interval_rounding_incompatible={bad_interval}")
    print(f"  bad_month_sum={bad_msum}, bad_days={bad_days}, bad_mean={bad_mean}, calendar_overflows={overflows}")
    print(f"  criterion_disagreements ({len(disagreements)}):")
    for item in disagreements:
        key, mon, r_s, d, ps_s, diff, bound, f_bad, i_bad = item
        print(f"    {key} {mon}: {r_s}*{d} vs {ps_s} -> |diff|={diff:.4f}, bound(d*er+ep)={bound:.4f}, fixed_bad={f_bad}, interval_bad={i_bad}")
    print(f"  2013 I month sum exact: Fraction={float(i2013_frac_sum):.2f}, Decimal={i2013_dec_sum} (printed=74448,1)")
    print("  season summary (key, sum_of_months, printed_total, match_0.05, dsum, printed_days):")
    for key, ssum, st_s, ok_s, dsum, sd, sm_s in season_checks:
        mm = float(parse_dec_frac(st_s) / 10)
        print(f"    {key}: sum={float(ssum):.2f}, printed={st_s} ({mm:.1f} mm), ok={ok_s}, dsum={dsum}, printed_days={sd}, printed_mean={sm_s}")

    # Check whether 2013 I 74448,1 vs 7448,11 could match printed mean 40,7
    mean_from_sum = i2013_frac_sum / 183
    mean_from_printed = parse_dec_frac("74448,1") / 183
    print(f"  2013 I mean checks: sum/183={float(mean_from_sum):.4f}, printed/183={float(mean_from_printed):.4f}, table_mean=40.7")

    print("\n[C] p.186 text 3-year monthly averages vs table 3-year averages")
    text_means = {
        "I": ["20,4", "25,7", "29,5", "37", "46,7", "52,0"],
        "II": ["22,8", "26,4", "30,2", "37,6", "46,4", "47,5"],
        "III": ["22,5", "27,0", "30,4", "37,1", "46,1", "46,4"],
    }
    months_order = ["Mar", "Apr", "May", "Jun", "Jul", "Aug"]
    for v, vals in text_means.items():
        avg = [sum(parse_dec_frac(TABLE_DATA[(v, y)][m][3]) for y in (2013, 2014, 2015)) / 3 for m in months_order]
        diffs = [float(a_ - parse_dec_frac(t_)) for a_, t_ in zip(avg, vals)]
        print(f"  {v}: text={vals} | table_3yr={[f'{float(x):.1f}' for x in avg]} | diff={[f'{d:+.1f}' for d in diffs]}")

    print("\n[D] Unit conversion check: 1 m3/ha = 0.1 mm")
    one_m3_ha_mm = Fraction(1, 10_000) * 1000
    assert one_m3_ha_mm == Fraction(1, 10)
    max_mean = max(parse_dec_frac(rec[3]) for ms in TABLE_DATA.values() for k, rec in ms.items() if k != "_season")
    print(f"  1 m3/ha = {float(one_m3_ha_mm):.1f} mm; max printed monthly daily mean = {float(max_mean):.1f} m3/ha/day")

    print("\n[E] Scaled integer contract (cm3/ha) and u32/u64 bounds")
    def net_norm_cm3(h_mm: int, alpha_kg: int, beta_bp: int, beta_f_bp: int) -> int:
        if any(type(x) is not int for x in (h_mm, alpha_kg, beta_bp, beta_f_bp)):
            raise ValueError("non-int")
        if not (0 < h_mm <= 5000 and 0 < alpha_kg <= 2700 and 0 < beta_bp <= 10000 and 0 <= beta_f_bp <= beta_bp):
            raise ValueError("domain")
        return h_mm * alpha_kg * (beta_bp - beta_f_bp)

    def eta_period_centi(rate: int, days: int, month_days: int) -> int:
        if any(type(x) is not int for x in (rate, days, month_days)):
            raise ValueError("non-int")
        u64_max = (1 << 64) - 1
        if not (28 <= month_days <= 31 and 1 <= days <= month_days and 0 <= rate <= u64_max // days):
            raise ValueError("overflow/domain")
        return rate * days

    pos = net_norm_cm3(1000, 1400, 2500, 1875)
    assert pos == 875_000_000
    # Verify scaling factor against Eq. (1): 1 m3 = 1e6 cm3
    assert Fraction(pos, 1_000_000) == eq1_si_m3_per_ha(Fraction(1), Fraction(14, 10), Fraction(25), Fraction(1875, 100))
    worst = 5000 * 2700 * 10000
    u32_max = (1 << 32) - 1
    u64_max = (1 << 64) - 1
    print(f"  pos_int: {pos} cm3/ha = {pos / 1e6:.1f} m3/ha")
    print(f"  worst_case: {worst} > u32_max ({u32_max}): {worst > u32_max}; <= u64_max ({u64_max}): {worst <= u64_max}")
    # Also check eta_period_centi positive & negative controls
    assert eta_period_centi(2000, 16, 31) == 32000
    neg_int = 0
    for fn, args in [
        (net_norm_cm3, (1000, 1400, 0, 0)),
        (net_norm_cm3, (1000, 1400, 2000, 2200)),
        (net_norm_cm3, (5001, 1400, 2500, 1875)),
        (net_norm_cm3, (1000, 1400, 25.0, 1875)),
        (eta_period_centi, (u64_max, 2, 30)),
        (eta_period_centi, (10, 40, 31)),
    ]:
        try:
            fn(*args)
            raise AssertionError(f"Should reject {fn.__name__}{args}")
        except ValueError:
            neg_int += 1
    print(f"  int_contract_rejections: {neg_int}/6 passed")
    # Demonstrate single-period guard cannot catch cross-period July overflow 6+15+19=40
    assert eta_period_centi(4715, 6, 31) and eta_period_centi(5886, 15, 31) and eta_period_centi(4737, 19, 31)
    print(f"  cross_period_jul_2013_I: individual days (6,15,19) all pass <=31, sum={6+15+19} > 31")

    # Sanity-check our transcription against key original counts
    assert n_rows == 137
    assert bad_fixed == 23
    assert bad_interval == 22
    assert bad_msum == 7
    assert bad_days == 5
    assert bad_mean == 7
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    run_checks()
