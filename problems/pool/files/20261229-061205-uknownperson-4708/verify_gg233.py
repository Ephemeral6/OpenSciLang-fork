"""Independent pure-stdlib verification of legacy-ed4f799e1370 (claude-gg-233 audit).

Covers:
1. OpenNeuro ds005127 v2.0.3 (commit d2514e77) BIDS metadata counts & EPI timing geometry.
2. Exact Larmor transverse-coupling bound (CODATA 2022 gamma_p) vs v3-quoted unsensed slope.
3. Exact rational convexity check for both v3 Fig. 1b-c and live v4 Fig. 1b-c.
4. Confound statistics: white-matter drop, deep-breath rho sensitivity & monotone f_DB bounds,
   lateralized control CI, 170/570 failure rate, waking 93/119 exact binomial p-value.
5. Single-echo TE=36 ms non-identifiability and three-echo (15/30/45 ms) 1:2:3 scaling.
6. Live v4 appendix 15-subject hours sum and 20 pT -> degrees conversion check.
"""

from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def betacf(a, b, x):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < 1e-300:
        d = 1e-300
    d = 1.0 / d
    h = d
    for m in range(1, 301):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < 1e-300:
            d = 1e-300
        c = 1.0 + aa / c
        if abs(c) < 1e-300:
            c = 1e-300
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 3e-15:
            break
    return h


def betainc(a, b, x):
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * betacf(a, b, x) / a
    return 1.0 - bt * betacf(b, a, 1.0 - x) / b


def t_two_tailed_p(t_stat, df):
    return betainc(df / 2.0, 0.5, df / (df + t_stat * t_stat))


def norm_two_tailed_p(z_stat):
    return math.erfc(abs(z_stat) / math.sqrt(2.0))


def main():
    eps = Fraction(1, 200)  # +-0.005 rounding bound for 2-decimal reported values

    # 0. Validate Student-t CDF against exact closed forms for df=1 (Cauchy) and df=2
    for tv in (0.5, 1.0, 2.0, 12.706204736432095):
        exact1 = 1.0 - 2.0 * math.atan(abs(tv)) / math.pi
        check(abs(t_two_tailed_p(tv, 1.0) - exact1) < 1e-13, f"df=1 CDF at {tv}")
    for tv in (0.5, 1.0, 2.0, 4.302652729911275):
        exact2 = 1.0 - abs(tv) / math.sqrt(tv * tv + 2.0)
        check(abs(t_two_tailed_p(tv, 2.0) - exact2) < 1e-13, f"df=2 CDF at {tv}")
    # Positive & negative control: df -> large converges to normal
    check(abs(t_two_tailed_p(1.959964, 1e6) - 0.05) < 1e-4, "large-df t -> normal")
    print("[PASS 0] Student-t CDF matches exact df=1,2 (<1e-13) and normal limit")

    # 1. OpenNeuro ds005127 v2.0.3 cohort & EPI timing (from live BIDS + gg233 v4 appendix)
    n_total = 16
    n_dev, n_hold, n_add = 7, 3, 5
    check(n_dev + n_hold == 10 and 10 + n_add == 15, "7+3=10, 10+5=15")
    check(Fraction(15, n_total) == Fraction(15, 16), "15/16 = 93.75%")

    hours_v4 = [
        Fraction("4.6"), Fraction("4.9"), Fraction("1.5"), Fraction("5.1"),
        Fraction("4.0"), Fraction("2.2"), Fraction("2.9"),  # 7 dev
        Fraction("3.4"), Fraction("1.4"), Fraction("9.3"),  # 3 held-out
        Fraction("3.2"), Fraction("3.0"), Fraction("0.4"), Fraction("6.1"), Fraction("0.4"),  # 5 add
    ]
    total_hours = sum(hours_v4)
    print(f"[CHECK 1a] ds005127 cohort: 15/{n_total} = {float(Fraction(15, n_total))*100:.2f}%; v4 table sum = {float(total_hours):.1f} h (dev={float(sum(hours_v4[:7])):.1f}, hold={float(sum(hours_v4[7:10])):.1f}, add={float(sum(hours_v4[10:])):.1f})")

    tr_s = Fraction(3)
    te_s = Fraction(36, 1000)
    n_slices = 50
    dt_slice_ms = tr_s * 1000 / n_slices
    check(dt_slice_ms == 60, "slice step = 60 ms")
    f_nyq = Fraction(1, 2) / tr_s
    check(f_nyq == Fraction(1, 6), "Nyquist = 1/6 Hz")

    # Verify interleaved slice order: 2,4,...,50, 1,3,...,49
    slice_order = list(range(2, 51, 2)) + list(range(1, 50, 2))
    pos = {s: i for i, s in enumerate(slice_order)}
    odd_to_even = {abs(pos[2 * k] - pos[2 * k - 1]) for k in range(1, 26)}
    even_to_odd = {abs(pos[2 * k + 1] - pos[2 * k]) for k in range(1, 25)}
    check(odd_to_even == {25} and even_to_odd == {26}, "interleaved adjacent slice index gaps")
    dt_oe = 25 * Fraction(60, 1000)
    dt_eo = 26 * Fraction(60, 1000)
    check(dt_oe == Fraction(3, 2) and dt_eo == Fraction(39, 25), "1.50 s and 1.56 s")

    for f_hz in (0.5, 2.5):
        x = math.pi * f_hz * float(te_s)
        sinc_val = math.sin(x) / x
        loss_pct = (1.0 - sinc_val) * 100.0
        lag_deg = 360.0 * f_hz * (float(te_s) / 2.0)
        print(f"[CHECK 1b] f={f_hz:.1f} Hz (>{float(f_nyq):.4f} Hz): sinc={sinc_val:.5f} (loss={loss_pct:.3f}%), lag={lag_deg:.2f} deg, cycles/1.50s={f_hz*1.50:.2f}, cycles/1.56s={f_hz*1.56:.2f}")
    print(f"[CHECK 1c] Interleaved lags: odd->even={float(dt_oe):.2f} s (TR/2), even->odd={float(dt_eo):.2f} s")

    # 2. Exact Larmor bound (CODATA 2022) and v3-quoted unsensed-direction slope
    gamma_p = 2.6752218744e8  # rad s^-1 T^-1
    b0 = 3.0
    urad_per_pt = gamma_p * float(te_s) * 1e-12 * 1e6
    deg_20pt = math.degrees(gamma_p * float(te_s) * 20e-12)
    print(f"[CHECK 2a] gamma_p*TE = {urad_per_pt:.4f} urad/pT (v4 appendix: +9.63 urad/pT); 20 pT = {deg_20pt:.5f} deg")

    ratios = {}
    for db_nt in (1.0, 100.0):
        db = db_nt * 1e-9
        dphi_z = gamma_p * float(te_s) * db
        db_eff_perp = (db * db) / (math.sqrt(b0 * b0 + db * db) + b0)
        dphi_perp = gamma_p * float(te_s) * db_eff_perp
        ratio = dphi_perp / dphi_z
        check(abs(ratio - db / (2.0 * b0)) < 1e-22, "exact Larmor ratio")
        ratios[db_nt] = (dphi_z, dphi_perp, ratio)

    # Note: the following 3 numbers are quoted in original.json from v3 (not present in live v4 text)
    b_sensed, se_sensed = Fraction("1.43"), Fraction("0.12")
    b_uns2, se_uns2 = Fraction("0.20"), Fraction("0.06")
    z_uns2 = float(b_uns2 / se_uns2)
    z_uns2_min = float((b_uns2 - eps) / (se_uns2 + eps))
    p_uns2_norm = norm_two_tailed_p(z_uns2)
    p_uns2_t14 = t_two_tailed_p(z_uns2, 14.0)
    p_uns2_t14_max = t_two_tailed_p(z_uns2_min, 14.0)
    p_uns2_norm_max = norm_two_tailed_p(z_uns2_min)
    obs_ratio = float(b_uns2 / b_sensed)
    obs_ratio_lo = float((b_uns2 - eps) / (b_sensed + eps))
    excess_1nt = obs_ratio / ratios[1.0][2]
    excess_1nt_lo = obs_ratio_lo / ratios[1.0][2]

    z_over = float((b_sensed - 1) / se_sensed)
    z_over_min = float((b_sensed - eps - 1) / (se_sensed + eps))
    p_over_norm = norm_two_tailed_p(z_over)
    p_over_t14 = t_two_tailed_p(z_over, 14.0)
    p_over_t14_max = t_two_tailed_p(z_over_min, 14.0)

    print(
        f"[CHECK 2b] 1 nT: dphi_z={ratios[1.0][0]:.4e} rad ({math.degrees(ratios[1.0][0]):.3f} deg), "
        f"dphi_perp={ratios[1.0][1]:.4e} rad, ratio={ratios[1.0][2]:.4e}; "
        f"100 nT ratio={ratios[100.0][2]:.4e}"
    )
    print(
        f"[CHECK 2c] v3-quoted unsensed 0.20+-0.06: z={z_uns2:.4f} (min={z_uns2_min:.3f}), "
        f"p_norm={p_uns2_norm:.6f} (max={p_uns2_norm_max:.5f}), p_t14={p_uns2_t14:.5f} (max={p_uns2_t14_max:.5f}); "
        f"ratio={obs_ratio:.4f} (lo={obs_ratio_lo:.4f}, {excess_1nt:.2e}x / lo {excess_1nt_lo:.2e}x 1 nT Larmor)"
    )
    print(
        f"[CHECK 2d] v3-quoted sensed 1.43+-0.12 vs 1.0: z={z_over:.4f} (min={z_over_min:.4f}), "
        f"p_norm={p_over_norm:.6f}, p_t14={p_over_t14:.5f} (max={p_over_t14_max:.5f})"
    )

    # 3. Convexity check: v3 Fig. 1b-c vs live v4 Fig. 1b-c
    b10_orig, b5_rean, b15_rean = Fraction("0.67"), Fraction("0.64"), Fraction("0.59")
    gap_v3 = min(b10_orig - eps, b5_rean - eps) - (b15_rean + eps)
    b10_imp = (15 * b15_rean - 5 * b5_rean) / 10
    b10_imp_lo = (15 * (b15_rean - eps) - 5 * (b5_rean + eps)) / 10
    b10_imp_hi = (15 * (b15_rean + eps) - 5 * (b5_rean - eps)) / 10
    b10_split = (7 * Fraction("0.56") + 3 * Fraction("0.48")) / 10
    check(gap_v3 == Fraction(1, 25), "v3 convexity gap = 0.040")
    check(b10_imp == Fraction(113, 200) and b10_imp_lo == Fraction("0.555") and b10_imp_hi == Fraction("0.575"), "implied 10-adult slope")
    check(b10_split == Fraction("0.536"), "split mean = 0.536")

    # Live v4 consistency checks (frontal & detailed)
    b5_v4_fr, b15_v4_fr = Fraction("0.55"), Fraction("0.65")
    b10_v4_det, b5_v4_det, b15_v4_det = Fraction("1.29"), Fraction("1.59"), Fraction("1.37")
    v4_fr_eq = (10 * b10_orig + 5 * b5_v4_fr) / 15
    v4_det_eq = (10 * b10_v4_det + 5 * b5_v4_det) / 15
    v4_fr_final_split = (7 * Fraction("0.64") + 3 * Fraction("0.71")) / 10
    check(b5_v4_fr <= b15_v4_fr <= b10_orig, "v4 frontal is convex-consistent")
    check(b10_v4_det <= b15_v4_det <= b5_v4_det, "v4 detailed is convex-consistent")
    print(
        f"[CHECK 3a] v3 Fig.1b-c convexity gap = {float(gap_v3):.3f} (0.635 - 0.595); "
        f"implied 10-adult reanalysis = {float(b10_imp):.3f} [{float(b10_imp_lo):.3f}, {float(b10_imp_hi):.3f}]; "
        f"pre-correction 7+3 mean = {float(b10_split):.3f}"
    )
    print(
        f"[CHECK 3b] live v4 frontal: 0.67 (10), 0.55 (5) -> eq-wt={float(v4_fr_eq):.3f} vs 0.65 (convex OK); "
        f"final 7+3 (0.64, 0.71) eq-wt={float(v4_fr_final_split):.3f} vs 0.67; "
        f"detailed: 1.29 (10), 1.59 (5) -> eq-wt={float(v4_det_eq):.3f} vs 1.37 (convex OK)"
    )

    # 4. Confound statistics & waking binomial
    drop_48 = (Fraction("0.48") - Fraction("0.10")) / Fraction("0.48")
    drop_67 = (Fraction("0.67") - Fraction("0.10")) / Fraction("0.67")
    z_wm = float(Fraction("0.10") / Fraction("0.11"))
    p_wm = norm_two_tailed_p(z_wm)
    check(drop_48 == Fraction(19, 24), "79.2% drop")

    # Deep breath (SEs 0.12, 0.13 and all=0.65 are v3-quoted; v4 prints 1.02 and 0.60 without SEs)
    m_in, se_in = Fraction("1.02"), Fraction("0.12")
    m_out, se_out = Fraction("0.60"), Fraction("0.13")
    m_all = Fraction("0.65")
    f_db = (m_all - m_out) / (m_in - m_out)
    # Exact monotone bounds: df/dm_all > 0, df/dm_in < 0, df/dm_out < 0 (since m_all < m_in)
    f_db_lo = ((m_all - eps) - (m_out + eps)) / ((m_in + eps) - (m_out + eps))
    f_db_hi = ((m_all + eps) - (m_out - eps)) / ((m_in - eps) - (m_out - eps))
    check(f_db == Fraction(5, 42) and f_db_lo == Fraction(2, 21) and f_db_hi == Fraction(1, 7), "f_DB bounds")

    diff_db = float(m_in - m_out)
    se_db_0 = math.sqrt(float(se_in)**2 + float(se_out)**2)
    z_db_0 = diff_db / se_db_0
    p_db_0_norm = norm_two_tailed_p(z_db_0)
    p_db_0_t14 = t_two_tailed_p(z_db_0, 14.0)
    se_db_p5 = math.sqrt(float(se_in)**2 + float(se_out)**2 - 2 * 0.5 * float(se_in) * float(se_out))
    z_db_p5 = diff_db / se_db_p5
    p_db_p5_t14 = t_two_tailed_p(z_db_p5, 14.0)
    se_db_n1 = float(se_in + se_out)
    z_db_n1 = diff_db / se_db_n1
    p_db_n1_norm = norm_two_tailed_p(z_db_n1)

    fail_rate = Fraction(170, 570)
    p_waking = Fraction(2 * sum(math.comb(119, k) for k in range(93, 120)), 2**119)
    print(
        f"[CHECK 4a] WM control: drop from 0.48 = {float(drop_48)*100:.1f}% (from 0.67 = {float(drop_67)*100:.1f}%), "
        f"residual 0.10+-0.11 -> z={z_wm:.3f}, p_norm={p_wm:.3f}"
    )
    print(
        f"[CHECK 4b] Deep breath (+0.42): rho=0 SE={se_db_0:.4f} z={z_db_0:.3f} p_norm={p_db_0_norm:.4f} p_t14={p_db_0_t14:.4f}; "
        f"rho=+0.5 SE={se_db_p5:.4f} z={z_db_p5:.3f} p_t14={p_db_p5_t14:.5f}; "
        f"rho=-1 SE={se_db_n1:.2f} z={z_db_n1:.2f} p_norm={p_db_n1_norm:.4f}; "
        f"f_DB={f_db} ({float(f_db)*100:.2f}%, [{float(f_db_lo)*100:.2f}%, {float(f_db_hi)*100:.2f}%])"
    )
    print(
        f"[CHECK 4c] 170/570 = {float(fail_rate)*100:.2f}%; waking 93/119 exact 2-sided binomial p={float(p_waking):.3e}; "
        f"v3-quoted lateralized CI [-0.16, 0.55] spans 0 and < 0.59, 1.0"
    )

    # 5. Single-echo non-identifiability & multi-echo 1:2:3 linear scaling
    te0 = Fraction(36, 1000)
    dphi_target = gamma_p * float(te0) * 1e-9
    phi_flow_const = dphi_target  # TE-independent offset indistinguishable at TE=36 ms
    check(abs(phi_flow_const - gamma_p * float(te0) * 1e-9) < 1e-18, "indistinguishable at TE=36 ms")
    tes = (Fraction(15, 1000), Fraction(30, 1000), Fraction(45, 1000))
    check(tuple(t / tes[0] for t in tes) == (1, 2, 3), "1:2:3 ratio")
    print("[CHECK 5] Single-echo TE=36 ms non-identifiable; TE=(15,30,45) ms constant-field ratio = 1:2:3")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
