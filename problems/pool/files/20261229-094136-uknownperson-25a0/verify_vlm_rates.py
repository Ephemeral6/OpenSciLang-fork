"""Independent verification of VLM sign convention, Table 2 GIA uncorrection,
Table 3 95% CL classification, contract checks, base-period dates, and Fig. 3
digitized 2025 bar consistency (Watson & Lim 2026, GeoHazards 7(2):51).

Uses Python standard library only (fractions, decimal).
"""
from decimal import Decimal, ROUND_HALF_EVEN
from fractions import Fraction as F


def round2_half_even(x_frac):
    d = Decimal(x_frac.numerator) / Decimal(x_frac.denominator)
    return d.quantize(Decimal("0.01"), rounding=ROUND_HALF_EVEN)


def check_contract(rel, vlm, rel_epoch, vlm_window, vlm_sign):
    if vlm_sign != "uplift_positive":
        raise ValueError("vlm_sign must be uplift_positive")
    for item in (rel, vlm):
        if type(item) is not tuple or len(item) != 2 or item[1] != "mm/yr":
            raise ValueError("rate must be (Fraction|int, 'mm/yr')")
        if type(item[0]) not in (int, F) or abs(item[0]) > 50:
            raise ValueError("rate magnitude out of domain [-50, 50]")
    if (
        type(rel_epoch) is not int
        or type(vlm_window) is not tuple
        or len(vlm_window) != 2
        or any(type(y) is not int for y in vlm_window)
    ):
        raise ValueError("epoch and window must be integer years")
    a, b = vlm_window
    if not (a <= rel_epoch <= b):
        raise ValueError("epoch outside ordered VLM window")
    return (rel[0] + vlm[0], "mm/yr")


def check_report_2025(rel, vlm, epoch, monthly_window, vlm_sign):
    if (
        epoch != 2025
        or type(monthly_window) is not tuple
        or len(monthly_window) != 2
        or any(type(m) is not int for m in monthly_window)
        or monthly_window != (199301, 202507)
    ):
        raise ValueError("report_2025 requires epoch=2025 and window=(199301, 202507)")
    return check_contract(rel, vlm, epoch, (1993, 2025), vlm_sign)


def main():
    print("=== A. Table 2: 2024 + GIA and percentage change vs 2019 ===")
    t2 = [
        ("whole", "3.55", "3.08", "0.50", "3.58", "0.85"),
        ("A", "3.68", "3.23", "0.54", "3.77", "2.45"),
        ("B", "3.41", "3.01", "0.50", "3.51", "2.93"),
        ("C", "4.15", "4.09", "0.51", "4.60", "10.84"),
        ("D", "3.30", "2.77", "0.47", "3.24", "-1.82"),
    ]
    all_ok = True
    for name, r19, r24, gia, adj, pct in t2:
        calc_adj = F(r24) + F(gia)
        calc_pct = (calc_adj - F(r19)) / F(r19) * 100
        ok = (calc_adj == F(adj)) and (round2_half_even(calc_pct) == Decimal(pct))
        all_ok &= ok
        print(
            f"  {name:5s}: 2024+GIA={float(calc_adj):.2f} (table {adj}) | "
            f"pct={float(calc_pct):+.4f}% (rounded {round2_half_even(calc_pct)}, table {pct}) | OK={ok}"
        )
    sub_mean = sum((F(r[4]) - F(r[1])) / F(r[1]) * 100 for r in t2[1:]) / 4
    print(f"  All Table 2 rows match: {all_ok} | mean(A..D) pct = {float(sub_mean):.4f}%")
    wrong_gia = [
        (r[0], float(round2_half_even((F(r[2]) - F(r[3]) - F(r[1])) / F(r[1]) * 100)))
        for r in t2
    ]
    print(f"  Negative control (subtract GIA): {wrong_gia}")

    print("\n=== B. Table 3 ALT-TG VLM (1-sigma -> ±1.96 sigma normal approx) ===")
    t3 = [
        ("Incheon", "1.82", "0.59", "uplift"),
        ("Mokpo", "-1.39", "0.52", "subsidence"),
        ("Jeju", "-1.56", "0.45", "subsidence"),
        ("Yeosu", "2.17", "0.44", "uplift"),
        ("Busan", "0.27", "0.33", "none"),
        ("Ulsan", "0.1", "0.39", "none"),
        ("Mukho", "0.68", "0.52", "none"),
    ]
    z = F("1.96")
    for st, v, s, expected in t3:
        lo = F(v) - z * F(s)
        hi = F(v) + z * F(s)
        got = "uplift" if lo > 0 else ("subsidence" if hi < 0 else "none")
        assert got == expected
        print(f"  {st:8s}: [{float(lo):+.4f}, {float(hi):+.4f}] -> {got:10s} (text={expected})")
    print(f"  Mean uplift (Incheon, Yeosu)     = {float((F('1.82') + F('2.17')) / 2):.3f} mm/yr")
    print(f"  Mean subsidence (Mokpo, Jeju)    = {float((F('-1.39') + F('-1.56')) / 2):.3f} mm/yr")

    print("\n=== C. Sign convention tests (from Sec 3.1 text + Table 3) ===")
    inch_geo = F("5.7")
    inch_vlm = F("1.82")
    jeju_rel = F("5.6")
    jeju_vlm = F("-1.56")
    print(f"  If geo=rel+VLM: Incheon implied rel = {float(inch_geo - inch_vlm):.2f} (in (3.5, 5.6])")
    print(f"  If geo=rel-VLM: Incheon implied rel = {float(inch_geo + inch_vlm):.2f} (> max rel Jeju 5.6 -> contradiction)")
    print(f"  If geo=rel+VLM: Jeju implied geo    = {float(jeju_rel + jeju_vlm):.2f} (<= max geo Incheon 5.7)")
    print(f"  If geo=rel-VLM: Jeju implied geo    = {float(jeju_rel - jeju_vlm):.2f} (> max geo Incheon 5.7 -> contradiction)")
    print(f"  If Sec 3.1 Mokpo>=3.7 held literally: rel >= {float(F('3.7') - F('-1.39')):.2f} (compare Fig. 3 below!)")

    print("\n=== C2. Figure 3 full-res PNG (2380x3776) digitized 2025 bars (mm/yr) ===")
    # Measured independently via 9-tick OLS calibration per panel (residual < 0.009 mm/yr).
    # Note: Yeosu's geocentric bar is bisected by the horizontal global-mean red line (~4.5),
    # introducing a slight ~-0.04 mm/yr centroid shift under dark-pixel filtering.
    fig3 = [
        ("Incheon", "3.894", "1.823", "1.82", "5.706"),
        ("Mokpo",   "3.656", "-1.392", "-1.39", "2.264"),
        ("Jeju",    "5.639", "-1.570", "-1.56", "4.084"),
        ("Yeosu",   "2.119", "2.179", "2.17", "4.252"),
        ("Busan",   "2.616", "0.264", "0.27", "2.884"),
        ("Ulsan",   "3.597", "0.100", "0.10", "3.704"),
        ("Mukho",   "3.003", "0.679", "0.68", "3.671"),
    ]
    print(f"  {'Station':8s} {'Rel_f':>6s} {'VLM_f':>6s} {'VLM_t3':>6s} {'Geo_f':>6s} {'Rel+VLMt':>8s} {'Resid':>7s}")
    for st, r, vf, vt, g in fig3:
        resid = F(g) - (F(r) + F(vt))
        print(f"  {st:8s} {float(F(r)):6.2f} {float(F(vf)):6.2f} {float(F(vt)):6.2f} {float(F(g)):6.2f} {float(F(r)+F(vt)):8.2f} {float(resid):+7.2f}")
    print("  Note: Fig. 3 shows Mokpo geocentric ~2.26 (<3.7) and Mukho ~3.67 (~3.7), indicating Sec 3.1 likely swapped Mokpo/Mukho.")

    print("\n=== D. Revised contract positive & rejection tests ===")
    up = "uplift_positive"
    win_m = (199301, 202507)
    win_y = (1993, 2025)
    assert check_report_2025((F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2025, win_m, up) == (F("5.7"), "mm/yr")
    assert check_report_2025((F("5.6"), "mm/yr"), (F("-1.56"), "mm/yr"), 2025, win_m, up) == (F("4.04"), "mm/yr")
    assert check_contract((F("3.0"), "mm/yr"), (F("1.82"), "mm/yr"), 2019, win_y, up) == (F("4.82"), "mm/yr")
    # Demonstrate label spoofing is NOT detectable from numeric value alone
    assert check_contract((F("0.00182"), "mm/yr"), (F("1.82"), "mm/yr"), 2025, win_y, up) == (F("1.82182"), "mm/yr")
    bad_cases = [
        (check_contract, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2025, win_y, "subsidence_positive"),
        (check_contract, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2025, win_y, None),
        (check_contract, (F("0.00182"), "m/yr"), (F("1.82"), "mm/yr"), 2025, win_y, up),
        (check_contract, (F("3.88"), "mm/yr"), (F("1820"), "um/yr"), 2025, win_y, up),
        (check_contract, (F("3.88"), "mm/yr"), (F("1820"), "mm/yr"), 2025, win_y, up),
        (check_contract, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 1980, win_y, up),
        (check_contract, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2026, win_y, up),
        (check_contract, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2026, (2026, 2025), up),
        (check_contract, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2025.0, win_y, up),
        (check_report_2025, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2019, win_m, up),
        (check_report_2025, (F("3.88"), "mm/yr"), (F("1.82"), "mm/yr"), 2025, (199301, 202512), up),
    ]
    for fn, *args in bad_cases:
        try:
            fn(*args)
            raise AssertionError(f"Expected rejection: {args}")
        except ValueError:
            pass
    print(f"  All {len(bad_cases)} invalid cases rejected; positive & spoof-limit assertions passed.")

    print("\n=== E. Base-period date discrepancies ===")
    w19 = F(2019 * 12 + 5 - (1992 * 12 + 9), 12)
    w24 = F(2024 * 12 + 11 - (1999 * 12 + 2), 12)
    offset = F(1999 * 12 + 2 - (1992 * 12 + 9), 12)
    print(f"  Sec 2.4 ('May 1999') vs Table 2 fn2 ('May 2019'): diff = {2019 - 1999} yr")
    print(f"  Sec 2.1 ('10 Nov 2024') vs Table 2 fn3/Fig 4 ('19 Nov 2024'): diff = {19 - 10} days")
    print(f"  Approx spans: 2019 map = {float(w19):.2f} yr, 2024 map = {float(w24):.2f} yr, start offset = {float(offset):.2f} yr")


if __name__ == "__main__":
    main()
