"""Independent verification for legacy-c979727c2344 (CRE gamma unit chain & toy model).

Recomputes unit conversions, Fig. 3 regression evaluations, fractional changes,
sensitivities, fixed-point integer examples, synthetic 10-day toy series A/B,
saturation-vs-averaging non-commutativity, cap sensitivity sweep, and negative
controls using Python's standard library only. Executes no author-supplied code.
"""
from __future__ import annotations

from fractions import Fraction as F
import math


def check(name: str, got, expected, passed: list[str]) -> None:
    if got != expected:
        raise AssertionError(f"{name}: got {got!r}, expected {expected!r}")
    passed.append(name)


def ols_slope(x: list[F], y: list[F]) -> F:
    n = len(x)
    assert n >= 2 and len(y) == n
    mx = sum(x, F(0)) / n
    my = sum(y, F(0)) / n
    sxy = sum(((a - mx) * (b - my) for a, b in zip(x, y)), F(0))
    sxx = sum(((a - mx) ** 2 for a in x), F(0))
    if sxx == 0:
        raise ValueError("constant predictor")
    return sxy / sxx


def nearest_rank(vals: list[F], q: F) -> F:
    s = sorted(vals)
    k = math.ceil(q * len(s))
    return s[max(k, 1) - 1]


def main() -> int:
    passed: list[str] = []
    LV = F(2_500_000)
    DAY = F(86_400)
    W_PER_MMD = LV / DAY
    G0 = F(75, 1000)

    # T1: unit conversion
    check("w_per_mmd", W_PER_MMD, F(3125, 108), passed)
    check("w_per_mmd_float", f"{float(W_PER_MMD):.6f}", "28.935185", passed)
    g_nolv = G0 * W_PER_MMD
    check("g_nolv_4dp", f"{float(g_nolv):.4f}", "2.1701", passed)

    # T2: Fig. 3 regression lines evaluated at gamma_obs = 0.075 and unit errors
    lines = [
        ("hist_3b", F("-504.15"), F("119.58"), F("81.92"), F("81.76875"), F("-0.15125"), "-974.50"),
        ("ssp245_3d", F("-546.28"), F("133.82"), F("92.74"), F("92.849"), F("0.109"), "-1051.68"),
        ("ssp585_3f", F("-547.20"), F("142.55"), F("101.36"), F("101.51"), F("0.15"), "-1044.95"),
    ]
    for name, b, a, paper, exp_y, exp_diff, exp_nolv in lines:
        y = a + b * G0
        y_nolv = a + b * g_nolv
        check(f"{name}_y", y, exp_y, passed)
        check(f"{name}_diff", y - paper, exp_diff, passed)
        check(f"{name}_nolv", f"{float(y_nolv):.2f}", exp_nolv, passed)
        print(f"T2 {name}: y={float(y):.5f}, paper={float(paper):.2f}, diff={float(y - paper):.5f}, no_Lv={float(y_nolv):.2f}")

    g_twice = G0 / W_PER_MMD
    y_twice = F("119.58") + F("-504.15") * g_twice
    check("hist_g_twice", f"{float(g_twice):.6f}", "0.002592", passed)
    check("hist_y_twice", f"{float(y_twice):.2f}", "118.27", passed)

    # T3: fractional changes and sensitivities
    h, f245, f585 = F("81.92"), F("92.74"), F("101.36")
    r245 = (f245 - h) / h * 100
    r585 = (f585 - h) / h * 100
    check("r245_3dp", f"{float(r245):.3f}", "13.208", passed)
    check("r585_3dp", f"{float(r585):.3f}", "23.730", passed)
    check("s245_from_paper_pct", f"{13.02 / 1.96:.3f}", "6.643", passed)
    check("s245_from_ratio", f"{float(r245) / 1.96:.3f}", "6.739", passed)
    check("s585_from_paper_pct", f"{23.75 / 3.73:.3f}", "6.367", passed)
    check("uncon_s245", f"{14.86 / 1.96:.3f}", "7.582", passed)
    check("uncon_s585", f"{28.85 / 3.73:.3f}", "7.735", passed)

    # Fixed-point integer spec checks
    def emergent_pe_centi(g_num: int, g_den: int, a_centi: int, b_centi: int) -> int:
        assert g_den > 0 and g_num < g_den
        A_val = a_centi * g_den
        B_val = b_centi * g_num
        assert A_val >= B_val
        return (A_val - B_val) // g_den

    def fractional_change_bp(H: int, Fut: int) -> int:
        assert H > 0
        return (10_000 * (Fut - H)) // H

    check("fp_hist_centi", emergent_pe_centi(75, 1000, 11958, 50415), 8176, passed)
    check("fp_hist_quant_err", F("81.76875") - F("81.76"), F("0.00875"), passed)
    check("fp_bp_neg_round_down", fractional_change_bp(3, 2), -3334, passed)
    check("fp_bp_max_u32", fractional_change_bp(1, 2**32 - 1), 42_949_672_940_000, passed)
    check("fp_u32_sq_fits_u64", (2**32 - 1) ** 2 < 2**64, True, passed)
    check("fp_bp_max_exceeds_i32", 42_949_672_940_000 > 2**31 - 1, True, passed)
    check("fp_bp_max_fits_i64", 42_949_672_940_000 < 2**63 - 1, True, passed)

    # T4: Synthetic 10-day toy series (A: 1 day x 30 mm; B: 3 days x 10 mm)
    A = [F(0)] * 10
    A[3] = F(30)
    B = [F(0)] * 10
    B[2] = B[3] = B[4] = F(10)
    FS = F(15) * W_PER_MMD

    def lin(q: F) -> F:
        return -G0 * q

    def sat(q: F) -> F:
        return -G0 * min(q, FS)

    for tag, s, exp_q95, exp_sat in [("A", A, F(30), F(3, 80)), ("B", B, F(10), F(3, 40))]:
        lvp = [v * W_PER_MMD for v in s]
        agg5 = [sum(s[i:i + 5], F(0)) for i in (0, 5)]
        check(f"T4_{tag}_total", sum(s, F(0)), F(30), passed)
        check(f"T4_{tag}_mean", sum(s, F(0)) / 10, F(3), passed)
        check(f"T4_{tag}_agg5", agg5, [F(30), F(0)], passed)
        check(f"T4_{tag}_q95", nearest_rank(s, F(95, 100)), exp_q95, passed)
        g_lin = -ols_slope(lvp, [lin(q) for q in lvp])
        g_sat = -ols_slope(lvp, [sat(q) for q in lvp])
        check(f"T4_{tag}_lin_gamma", g_lin, F(3, 40), passed)
        check(f"T4_{tag}_sat_gamma", g_sat, exp_sat, passed)

        means5 = lambda vals: [sum(vals[i:i + 5], F(0)) / 5 for i in (0, 5)]
        g_sat_then_avg = -ols_slope(means5(lvp), means5([sat(q) for q in lvp]))
        g_avg_then_sat = -ols_slope(means5(lvp), [sat(q) for q in means5(lvp)])
        check(f"T4_{tag}_sat_then_avg", g_sat_then_avg, exp_sat, passed)
        check(f"T4_{tag}_avg_then_sat", g_avg_then_sat, F(3, 40), passed)
        print(
            f"T4 {tag}: q95={exp_q95}, lin={g_lin}, sat={g_sat}, "
            f"sat->avg={g_sat_then_avg}, avg->sat={g_avg_then_sat}"
        )

    # Negative control: constant predictor rejected
    try:
        ols_slope([F(1)] * 10, [F(0)] * 10)
    except ValueError:
        passed.append("neg_ctrl_constant_predictor_rejected")
    else:
        raise AssertionError("constant predictor should raise ValueError")

    # T5: 5-day cumulative misused as daily mm/d
    s5 = [sum(B[i:i + 5], F(0)) for i in (0, 5)]
    check("T5_ratio_max", max(s5) / max(B), F(3), passed)
    check("T5_mean_rate", [v / 5 for v in s5], [F(6), F(0)], passed)

    # Sensitivity sweep over saturation cap
    for cap in (5, 10, 15, 20, 30):
        fs_c = F(cap) * W_PER_MMD
        sat_c = lambda q, fsc=fs_c: -G0 * min(q, fsc)
        lvp_a = [v * W_PER_MMD for v in A]
        lvp_b = [v * W_PER_MMD for v in B]
        ga = -ols_slope(lvp_a, [sat_c(q) for q in lvp_a])
        gb = -ols_slope(lvp_b, [sat_c(q) for q in lvp_b])
        print(f"sweep cap={cap:2d} mm/d: gamma_A={ga} ({float(ga):.6f}), gamma_B={gb} ({float(gb):.6f})")
    passed.append("sweep_caps_computed")

    print(f"PASS: {len(passed)} independent checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
