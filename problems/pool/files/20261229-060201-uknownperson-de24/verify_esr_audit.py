"""Independent verification script for legacy-0cc8f1ae4f1a.

Primary source: D. J. Bartlett, H. Desmond, & P. G. Ferreira,
"Exhaustive Symbolic Regression", arXiv:2211.11461v2 (May 2023).
Uses Python standard library only (math, fractions, decimal).
"""

import math
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 50


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def dec_ln(x: Decimal) -> Decimal:
    return x.ln()


def dec_exp(x: Decimal) -> Decimal:
    return x.exp()


def dec_sqrt(x: Decimal) -> Decimal:
    return x.sqrt()


def exact_taylor_x_pow_x(max_deg: int = 5) -> list[Fraction]:
    """Exact Taylor coefficients of (1+z)^(1+z) = exp((1+z)*ln(1+z)) at z=0."""
    # g(z) = (1+z)*ln(1+z) = z + sum_{n>=2} (-1)^n / (n*(n-1)) * z^n
    a = [Fraction(0), Fraction(1)]
    for n in range(2, max_deg + 1):
        a.append(Fraction((-1) ** n, n * (n - 1)))
    c = [Fraction(1)]
    for n in range(1, max_deg + 1):
        s = Fraction(0)
        for k in range(1, n + 1):
            s += k * a[k] * c[n - k]
        c.append(s / n)
    return c


def simpson(fn, lo: float, hi: float, n: int = 4000) -> float:
    h = (hi - lo) / n
    s = fn(lo) + fn(hi)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * fn(lo + i * h)
    return s * h / 3.0


def dec_simpson(fn, lo: Decimal, hi: Decimal, n: int = 2000) -> Decimal:
    h = (hi - lo) / Decimal(n)
    s = fn(lo) + fn(hi)
    for i in range(1, n):
        w = Decimal(4 if i % 2 else 2)
        s += w * fn(lo + h * Decimal(i))
    return s * h / Decimal(3)


def dec_bisect(fn, lo: Decimal, hi: Decimal, steps: int = 160) -> Decimal:
    flo = fn(lo)
    fhi = fn(hi)
    require((flo < 0 < fhi) or (fhi < 0 < flo), "Bracket does not change sign")
    for _ in range(steps):
        mid = (lo + hi) / Decimal(2)
        fmid = fn(mid)
        if (flo < 0 and fmid < 0) or (flo > 0 and fmid > 0):
            lo, flo = mid, fmid
        else:
            hi, fhi = mid, fmid
    return (lo + hi) / Decimal(2)


def main() -> None:
    print("== 1. Exact IAU constants and primary-source parameters ==")
    pi_d = Decimal("3.1415926535897932384626433832795028841971693993751")
    au_m = Decimal("149597870700")
    pc_m = au_m * Decimal(648000) / pi_d
    mpc_km = pc_m * Decimal("1e3")  # 1 Mpc = 1e6 pc = 1e3 * pc_m km
    gyr_s = Decimal("365.25") * Decimal(86400) * Decimal("1e9")
    mpc_kms_gyr = mpc_km / gyr_s
    c_kms = Decimal("299792.458")
    print(f"  1 Mpc / (1 km/s) = {float(mpc_kms_gyr):.8f} Gyr")
    print(f"  1 Mpc / (1 km/s) = {float(mpc_km):.8e} s")

    # Table II values from arXiv:2211.11461v2 main.tex (tab:panth_results, p. 9)
    th0_esr = Decimal("5345.02")
    h0_esr = dec_sqrt(th0_esr)
    th0_lcdm = Decimal("3591.09")
    th1_lcdm = Decimal("1773.63")
    h02_lcdm = th0_lcdm + th1_lcdm
    h0_lcdm = dec_sqrt(h02_lcdm)
    om_lcdm = th1_lcdm / h02_lcdm
    ol_lcdm = th0_lcdm / h02_lcdm
    print(f"  ESR Table II Rank 1: theta_0={th0_esr}, H0={float(h0_esr):.6f} km/s/Mpc")
    print(
        f"  LCDM Table II Rank 37: theta_0={th0_lcdm}, theta_1={th1_lcdm}, "
        f"H0={float(h0_lcdm):.6f}, Omega_m0={float(om_lcdm):.6f}, Omega_L0={float(ol_lcdm):.6f}"
    )

    print("\n== 2. Exact Eq. (5) -> Eq. (6) MDL derivation audit (p. 6) ==")
    ln2 = dec_ln(Decimal(2))
    ln3 = dec_ln(Decimal(3))
    ln12 = dec_ln(Decimal(12))
    # Verify stationary point of L(Delta) = (1/24)*I*Delta^2 - ln(Delta) for I = 7.5
    i_test = Decimal("7.5")
    d_star = dec_sqrt(Decimal(12) / i_test)
    d1 = i_test * d_star / Decimal(12) - Decimal(1) / d_star
    d2 = i_test / Decimal(12) + Decimal(1) / (d_star * d_star)
    require(abs(d1) < Decimal("1e-45") and d2 > 0, "Optimum condition failed")
    print(f"  Stationarity check at I=7.5, Delta*=sqrt(12/I): L'(Delta*)={float(d1):.2e}, L''(Delta*)={float(d2):.6f} > 0")
    for p in (1, 2, 3):
        paper_const = -(Decimal(p) / Decimal(2)) * ln3
        exact_const = Decimal(p) * ln2 + Decimal(p) / Decimal(2) - (Decimal(p) / Decimal(2)) * ln12
        diff = exact_const - paper_const
        require(abs(diff - Decimal(p) / Decimal(2)) < Decimal("1e-45"), "Omitted term != +p/2")
        print(
            f"  p={p}: Eq.(6) printed={float(paper_const):+.6f} | "
            f"exact={float(exact_const):+.6f} | omitted={float(diff):+.6f} nats"
        )
    # Also check Table II shifts relative to Rank 1 (p=1)
    t2_shifts = [
        ("II-1 (th0*x^x)", 1, Decimal("718.22")),
        ("II-2 (|th0|^(x^th1))", 2, Decimal("719.01")),
        ("II-3 (th0*|th1|^(-x))", 2, Decimal("719.05")),
        ("II-4 (th0*x^(x^th1))", 2, Decimal("719.13")),
        ("II-5 (|th0|^(|th1|^x))", 2, Decimal("720.02")),
        ("II-37 (LCDM)", 2, Decimal("723.13")),
        ("II-96 (LFluid)", 3, Decimal("725.10")),
    ]
    base_corr = t2_shifts[0][2] + Decimal("0.5")
    for label, p, tot in t2_shifts:
        corr = tot + Decimal("0.5") * Decimal(p)
        print(
            f"  {label:24s} p={p}: printed={tot:.2f} (dL={tot - t2_shifts[0][2]:+.2f}) "
            f"| +p/2={corr:.2f} (dL={corr - base_corr:+.2f})"
        )

    print("\n== 3. Full 14-row Table I & II arithmetic and k*ln(n) audit (p. 9) ==")
    # (tag, expr, printed_k, n_distinct_ops, res, fn, par, tot)
    rows = [
        ("I-1", "theta0*x^2", 5, 3, 8.36, 5.49, 2.53, 16.39),
        ("I-2", "|th0|^(x^th1)", 5, 3, 7.97, 5.49, 5.24, 18.70),
        ("I-3", "th0*|th1|^(-x)", 5, 4, 7.57, 6.93, 5.58, 20.08),
        ("I-4", "th0*x^th1", 5, 4, 8.35, 6.93, 5.08, 20.36),
        ("I-5", "x^2*(th0+x)", 7, 4, 8.36, 9.70, 2.53, 20.60),
        ("I-39", "th0+th1*x^3", 9, 4, 7.28, 12.48, 3.76, 23.51),
        ("I-84", "th0+th1*x^th2", 7, 5, 7.27, 11.27, 6.52, 25.06),
        ("II-1", "th0*x^x", 5, 4, 706.18, 6.93, 5.11, 718.22),
        ("II-2", "|th0|^(x^th1)", 9, 3, 705.11, 5.49, 8.41, 719.01),
        ("II-3", "th0*|th1|^(-x)", 5, 4, 701.79, 6.93, 10.33, 719.05),
        ("II-4", "th0*x^(x^th1)", 7, 4, 702.45, 9.70, 6.98, 719.13),
        ("II-5", "|th0|^(|th1|^x)", 5, 3, 701.88, 5.49, 12.64, 720.02),
        ("II-37", "th0+th1*x^3", 9, 4, 701.85, 12.48, 8.81, 723.13),
        ("II-96", "th0+th1*x^th2", 7, 5, 701.64, 11.27, 12.19, 725.10),
    ]
    k9_min = 9.0 * math.log(2.0)
    k5_n3 = 5.0 * math.log(3.0)
    max_sum_err = 0.0
    max_fn_err_13 = 0.0
    for tag, expr, k, n_ops, res, fn, par, tot in rows:
        fn_calc = k * math.log(n_ops)
        sum_calc = res + fn + par
        sum_err = abs(sum_calc - tot)
        max_sum_err = max(max_sum_err, sum_err)
        require(sum_err <= 0.015, f"Sum mismatch on {tag}: {sum_calc} vs {tot}")
        if tag == "II-2":
            require(k9_min > fn and abs(k5_n3 - fn) < 0.005, "II-2 check failed")
            print(
                f"  {tag:5s} MISMATCH: printed k={k}, Function={fn:.2f}; "
                f"min for k=9,n>=2 is 9*ln(2)={k9_min:.6f} > {fn:.2f}; "
                f"5*ln(3)={k5_n3:.6f} (matches I-2 k=5, n=3)"
            )
        else:
            fn_err = abs(fn_calc - fn)
            max_fn_err_13 = max(max_fn_err_13, fn_err)
            require(fn_err < 0.01, f"Function mismatch on {tag}: {fn_calc} vs {fn}")
            print(
                f"  {tag:5s} OK: k={k}, n={n_ops}, k*ln(n)={fn_calc:.4f} (printed {fn:.2f}, diff={fn_calc-fn:+.4f}), "
                f"sum={sum_calc:.2f} (printed {tot:.2f}, diff={sum_calc-tot:+.2f})"
            )
    print(f"  13/14 rows max |k*ln(n) - printed| = {max_fn_err_13:.4f}; 14/14 rows max |sum - Total| = {max_sum_err:.2f}")

    print("\n== 4. Exact Taylor expansion (Eq. 17) and kinematic / energy-condition checks ==")
    coeffs = exact_taylor_x_pow_x(5)
    print(f"  Exact x^x Taylor coeffs c0..c5 = {[str(c) for c in coeffs]}")
    require(coeffs[:4] == [Fraction(1), Fraction(1), Fraction(1), Fraction(1, 2)], "Eq. 17 mismatch")
    require(coeffs[4] == Fraction(1, 3) and coeffs[5] == Fraction(1, 12), "Higher-order Taylor mismatch")
    z3_overshoot = (coeffs[3] - om_lcdm_frac_check(th1_lcdm, h02_lcdm)) / om_lcdm_frac_check(th1_lcdm, h02_lcdm)
    print(f"  z^3 overshoot vs Table II LCDM (Omega_m0={float(om_lcdm):.6f}): {float(z3_overshoot)*100:+.2f}%")

    def q_esr(x: Decimal) -> Decimal:
        return Decimal(-1) + (x / Decimal(2)) * (Decimal(1) + dec_ln(x))

    def w_esr(x: Decimal) -> Decimal:
        return Decimal(-1) + (x / Decimal(3)) * (Decimal(1) + dec_ln(x))

    def j_esr(x: Decimal) -> Decimal:
        L = Decimal(1) + dec_ln(x)
        return Decimal(1) - x * L + (x * x / Decimal(2)) * (L * L + Decimal(1) / x)

    # Positive control: verify q(x) and j(x) numerically via central finite differences of a(t) / H^2(x)
    # Using identities: q = -1 + (x/2)*(d ln H^2 / dx),
    # j = q + 2*q^2 + x*(dq/dx)
    eps = Decimal("1e-12")
    for x_chk in (Decimal("1.0"), Decimal("2.0"), Decimal("3.261")):
        lnh2_p = dec_ln(th0_esr) + (x_chk + eps) * dec_ln(x_chk + eps)
        lnh2_m = dec_ln(th0_esr) + (x_chk - eps) * dec_ln(x_chk - eps)
        q_num = Decimal(-1) + (x_chk / Decimal(2)) * (lnh2_p - lnh2_m) / (Decimal(2) * eps)
        dq_num = (q_esr(x_chk + eps) - q_esr(x_chk - eps)) / (Decimal(2) * eps)
        j_num = q_num + Decimal(2) * q_num * q_num + x_chk * dq_num
        require(abs(q_num - q_esr(x_chk)) < Decimal("1e-10"), "q FD check failed")
        require(abs(j_num - j_esr(x_chk)) < Decimal("1e-9"), "j FD check failed")
    # Control: flat LCDM jerk == 1 identically at x = 2.0
    x_c = Decimal("2.0")
    q_l = lambda x: Decimal(-1) + (x / Decimal(2)) * (Decimal(3) * th1_lcdm * x * x) / (th0_lcdm + th1_lcdm * x**3)
    ql_c = q_l(x_c)
    dql_c = (q_l(x_c + eps) - q_l(x_c - eps)) / (Decimal(2) * eps)
    j_lcdm_c = ql_c + Decimal(2) * ql_c * ql_c + x_c * dql_c
    require(abs(j_lcdm_c - Decimal(1)) < Decimal("1e-10"), "LCDM jerk control failed")
    print("  Finite-difference controls passed for q(x), j(x), and flat-LCDM j(z=1)=1.0000000000")

    x_q0 = dec_bisect(q_esr, Decimal("1.0"), Decimal("3.0"))
    x_rad = dec_bisect(lambda x: w_esr(x) - Decimal(1) / Decimal(3), Decimal("1.0"), Decimal("5.0"))
    x_dec = dec_bisect(lambda x: w_esr(x) - Decimal(1), Decimal("1.0"), Decimal("5.0"))
    z_q0_lcdm = (Decimal(2) * ol_lcdm / om_lcdm) ** (Decimal(1) / Decimal(3)) - Decimal(1)
    x_min = dec_exp(Decimal(-1))
    hmin_ratio = dec_exp(-Decimal(1) / (Decimal(2) * dec_exp(Decimal(1))))
    require(w_esr(x_min) == Decimal(-1) or abs(w_esr(x_min) + Decimal(1)) < Decimal("1e-45"), "w(1/e) != -1")
    require(w_esr(x_min / Decimal(2)) < Decimal(-1), "NEC violation failed")
    print(f"  q=0: z={float(x_q0-1):.6f} (Table II LCDM: {float(z_q0_lcdm):.6f})")
    print(f"  w_eff=1/3 (radiation): z={float(x_rad-1):.6f}")
    print(f"  w_eff=+1 (DEC saturation): z={float(x_dec-1):.7f} (< Pantheon+ z_max=2.261)")
    print(
        f"  Future min H^2 at x=1/e={float(x_min):.6f} (a=e, z={float(x_min-1):.6f}), "
        f"H_min/H0={float(hmin_ratio):.6f}, w_eff(1/(2e))={float(w_esr(x_min/2)):.6f} < -1"
    )

    th0_ef = float(th0_esr)
    th0_lf = float(th0_lcdm)
    th1_lf = float(th1_lcdm)
    cf = float(c_kms)
    print("\n  Redshift table (ESR Table II Rank 1 vs Table II LCDM):")
    for z in (0.5, 1.0, 1.5, 2.0, 2.261, 2.33, 5.0, 10.0):
        x = 1.0 + z
        xd = Decimal(str(x))
        he = math.sqrt(th0_ef * math.exp(x * math.log(x)))
        hl = math.sqrt(th0_lf + th1_lf * (x**3))
        we = float(w_esr(xd))
        je = float(j_esr(xd))
        if z <= 2.33:
            dle = x * simpson(lambda zz: cf / math.sqrt(th0_ef * math.exp((1.0 + zz) * math.log(1.0 + zz))), 0.0, z, 4000)
            dll = x * simpson(lambda zz: cf / math.sqrt(th0_lf + th1_lf * ((1.0 + zz) ** 3)), 0.0, z, 4000)
            dmu = 5.0 * math.log10(dle / dll)
            print(
                f"    z={z:5.3f}: H_ESR={he:8.2f} vs LCDM={hl:6.2f} ({he/hl:6.3f}x) "
                f"| w={we:+6.3f} | j={je:+6.2f} | dmu={dmu:+.4f} mag"
            )
        else:
            print(
                f"    z={z:5.3f}: H_ESR={he:11.2f} vs LCDM={hl:7.2f} ({he/hl:9.2f}x) "
                f"| w={we:+6.3f} | j={je:+7.2f}"
            )
    log10_h_ratio_cmb = 0.5 * (
        (math.log10(th0_ef) + 1090.0 * math.log10(1090.0)) - math.log10(th0_lf + th1_lf * (1090.0**3))
    )
    print(f"    CMB z=1089: log10(H_ESR/H_LCDM)={log10_h_ratio_cmb:.2f} (H^2 ratio 10^{2*log10_h_ratio_cmb:.2f})")

    print("\n== 5. Cosmic age t0 and comoving horizon chi (with analytic tail bound) ==")
    h0t0_esr_25 = simpson(lambda x: math.exp(-(0.5 * x + 1.0) * math.log(x)), 1.0, 25.0, 8000)
    h0t0_esr_50 = simpson(lambda x: math.exp(-(0.5 * x + 1.0) * math.log(x)), 1.0, 50.0, 16000)
    # Analytic upper bound on int_{25}^inf x^{-(x/2+1)} dx <= 25^{-1} * int_{25}^inf 25^{-x/2} dx
    tail_age = (1.0 / 25.0) * math.exp(-12.5 * math.log(25.0)) / (0.5 * math.log(25.0))
    require(abs(h0t0_esr_25 - h0t0_esr_50) < 1e-12 and tail_age < 1e-18, "Age convergence failed")
    # Independent Decimal cross-check on [1, 25]
    h0t0_dec = dec_simpson(lambda x: dec_exp(-(Decimal("0.5") * x + Decimal(1)) * dec_ln(x)), Decimal(1), Decimal(25), 4000)
    print(f"  Age quadrature diff (float n=8000 vs Decimal n=4000): {float(abs(Decimal(str(h0t0_esr_25)) - h0t0_dec)):.2e}")
    require(abs(Decimal(str(h0t0_esr_25)) - h0t0_dec) < Decimal("1e-9"), "Age Decimal check failed")

    t0_esr = float(mpc_kms_gyr / h0_esr) * h0t0_esr_25
    t0_esr_planck = float(mpc_kms_gyr / Decimal("67.4")) * h0t0_esr_25
    h0t0_lcdm = float((Decimal(2) / (Decimal(3) * dec_sqrt(ol_lcdm))) * (dec_sqrt(ol_lcdm / om_lcdm)).asinh() if hasattr(Decimal(1), "asinh") else (2.0 / (3.0 * math.sqrt(float(ol_lcdm)))) * math.asinh(math.sqrt(float(ol_lcdm / om_lcdm))))
    t0_lcdm = float(mpc_kms_gyr / h0_lcdm) * h0t0_lcdm
    # Cross-check LCDM age via quadrature in u = 1/x
    h0t0_lcdm_q = simpson(
        lambda u: 1.0 / math.sqrt(float(ol_lcdm) * u * u + float(om_lcdm) / u),
        1e-9,
        1.0,
        20000,
    )
    require(abs(h0t0_lcdm - h0t0_lcdm_q) < 1e-5, "LCDM age quadrature check failed")
    om_p, ol_p, h0_p = 0.315, 0.685, 67.4
    h0t0_planck = (2.0 / (3.0 * math.sqrt(ol_p))) * math.asinh(math.sqrt(ol_p / om_p))
    t0_planck = float(mpc_kms_gyr) / h0_p * h0t0_planck
    print(f"  H0*t0: ESR={h0t0_esr_25:.8f} (tail<{tail_age:.2e}) | TabII_LCDM={h0t0_lcdm:.8f} | Planck18={h0t0_planck:.8f}")
    print(
        f"  t0:    ESR={t0_esr:.4f} Gyr (at H0=67.4: {t0_esr_planck:.4f} Gyr) "
        f"| TabII_LCDM={t0_lcdm:.4f} Gyr (diff={t0_esr-t0_lcdm:+.4f} Gyr, {(t0_esr-t0_lcdm)/t0_lcdm*100:+.2f}%) "
        f"| Planck18={t0_planck:.4f} Gyr"
    )

    chi_esr_int = simpson(lambda x: math.exp(-0.5 * x * math.log(x)), 1.0, 25.0, 8000)
    tail_chi = math.exp(-12.5 * math.log(25.0)) / (0.5 * math.log(25.0))
    chi_esr = float(c_kms / h0_esr) * chi_esr_int
    chi_lcdm = cf * simpson(lambda u: 1.0 / (u * u * math.sqrt(th0_lf + th1_lf / (u**3))), 1.0 / 1090.0, 1.0, 8000)
    print(
        f"  chi:   ESR(z->inf)={chi_esr:.2f} Mpc (tail_factor<{tail_chi:.2e}) "
        f"| TabII_LCDM(z=1089)={chi_lcdm:.2f} Mpc (ratio={chi_esr/chi_lcdm*100:.2f}%)"
    )

    print("\n== 6. Template closure under output rescaling (H -> H/100, y -> y/10000) ==")
    r2_th0, r2_th1 = 5280.11, 0.16
    r5_th0, r5_th1 = 1898.47, 1.14
    r2_x1 = (r2_th0 ** (1.0**r2_th1)) / 10000.0
    r2_x3261 = (r2_th0 ** (3.261**r2_th1)) / 10000.0
    r5_x1 = (r5_th0 ** (r5_th1**1.0)) / 10000.0
    r5_x3261 = (r5_th0 ** (r5_th1**3.261)) / 10000.0
    require(r2_x1 < 1.0 < r2_x3261 and r5_x1 < 1.0 < r5_x3261, "Crossing check failed")
    print(f"  Table II Rank 2 scaled /10000: y(1)={r2_x1:.6f}, y(3.261)={r2_x3261:.6f} (crosses 1)")
    print(f"  Table II Rank 5 scaled /10000: y(1)={r5_x1:.6f}, y(3.261)={r5_x3261:.6f} (crosses 1)")
    print(f"  Table II LCDM scaled /10000:   y(1)={(th0_lf+th1_lf)/10000:.6f}, y(3.261)={(th0_lf+th1_lf*3.261**3)/10000:.4f}")
    # Sign-of-log barrier check across sampled parameters
    for b in (0.1, 0.528011, 0.99):
        for t1 in (-2.0, -0.5, 0.16, 1.0, 2.0):
            require(b ** (1.0**t1) < 1.0 and b ** (3.261**t1) < 1.0, "Rank 2 barrier violated")
            if t1 > 0:
                require(b ** (t1**1.0) < 1.0 and b ** (t1**3.261) < 1.0, "Rank 5 barrier violated")
    # Degenerate zero-exponent check: b^0 == 1
    require(0.528011 ** (3.261**0.0) == 0.528011, "Wait: 3.261^0 = 1 -> b^1 = b < 1")
    h0_lcdm_gyr = float(h0_lcdm / mpc_kms_gyr)
    h0_lcdm_s = float(h0_lcdm / mpc_km)
    print(f"  In Gyr^-2: LCDM H0^2={h0_lcdm_gyr**2:.6e}, y_LCDM(3.261)={(th0_lf+th1_lf*3.261**3)/float(mpc_kms_gyr)**2:.6e} (both < 1)")
    print(f"  In s^-2:   LCDM H0^2={h0_lcdm_s**2:.6e}, y_LCDM(3.261)={(th0_lf+th1_lf*3.261**3)/float(mpc_km)**2:.6e} (both < 1)")
    print("  ALL INDEPENDENT CHECKS PASSED")


def om_lcdm_frac_check(th1: Decimal, h02: Decimal) -> Fraction:
    return Fraction(str(th1 / h02))


if __name__ == "__main__":
    main()
