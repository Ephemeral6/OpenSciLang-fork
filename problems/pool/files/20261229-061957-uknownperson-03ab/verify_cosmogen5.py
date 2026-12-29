"""Independent verification of cosmogen-5 audit (arXiv:2509.15453v2).

Checks:
1. Section 3.2 Eqs. (1)-(2): conformal-time vs scale-factor derivatives and
   the sign error in the first term of c_s^2, via sympy and exact Fractions.
2. Section 5 Eq. (8) (8th equation in main.tex): global analysis of
   rho_CG(a) = A / [D*a - ln(D*a)] in u = D*a > 0, Lambert-W extrema of w(u),
   four-interval theorem for adiabatic barotropic c_s^2(u), Laurent expansion
   at u = 1, finite-difference positive control, and grid straddling.
3. Table 2 rank-5 score identity and Table 3 marginal consistency checks
   (omega_b vs Omega_b closure, ln(10^10 A_s) gap and conditional sqrt(A_s)
   scaling, S_8 = sigma_8*sqrt(Omega_m/0.3), and 1D Gaussian S_8 diagnostics).

Single-threaded execution; no external files or local paths required.
"""

from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 50


def verify_section_3_2():
    print("== 1. Section 3.2 Eqs. (1)-(2): Symbolic & Exact Fraction Checks ==")
    a, rho0, w_sym = sp.symbols("a rho0 w", positive=True, real=True)
    rho_baro = rho0 * a ** (-3 * (1 + w_sym))
    rp = sp.diff(rho_baro, a)
    rpp = sp.diff(rho_baro, a, 2)
    w_from_eq1 = sp.simplify(-a * rp / (3 * rho_baro) - 1)
    p_baro = -sp.Rational(1, 3) * a * rp - rho_baro
    cs2_true_expr = sp.simplify(sp.diff(p_baro, a) / rp)
    cs2_eq2_expr = sp.simplify(a * rpp / (3 * rp) - sp.Rational(4, 3))
    assert w_from_eq1 == w_sym
    assert cs2_true_expr == w_sym
    assert sp.simplify(cs2_eq2_expr - (-w_sym - sp.Rational(8, 3))) == 0

    rho_f = sp.Function("rho")(a)
    p_f = -sp.Rational(1, 3) * a * sp.diff(rho_f, a) - rho_f
    cs2_gen = sp.simplify(sp.diff(p_f, a) / sp.diff(rho_f, a))
    cs2_eq2_gen = (
        a * sp.diff(rho_f, a, 2) / (3 * sp.diff(rho_f, a)) - sp.Rational(4, 3)
    )
    assert sp.simplify(
        cs2_gen
        - (-a * sp.diff(rho_f, a, 2) / (3 * sp.diff(rho_f, a)) - sp.Rational(4, 3))
    ) == 0
    assert sp.simplify(cs2_eq2_gen + cs2_gen + sp.Rational(8, 3)) == 0
    print(f"General true dp/drho (d/da): {cs2_gen}")
    print(f"General relation: cs2_Eq2 + cs2_true = {sp.simplify(cs2_eq2_gen + cs2_gen)}")

    tau = sp.Symbol("tau")
    rho_tau = sp.Function("rho")(tau)
    H_conf = sp.Symbol("H_conf", nonzero=True)
    w_tau_true = sp.simplify(-sp.diff(rho_tau, tau) / (3 * H_conf * rho_tau) - 1)
    w_tau_eq1 = -a * sp.diff(rho_tau, tau) / (3 * rho_tau) - 1
    diff_tau = sp.factor(w_tau_eq1 - w_tau_true)
    print(
        f"w_Eq1(d/dtau) - w_true(d/dtau) = {diff_tau} "
        "(zero iff d(rho)/dtau = 0 or H_conf = 1/a)"
    )

    cases = [
        ("radiation", Fraction(1, 3)),
        ("dust", Fraction(0)),
        ("quintessence", Fraction(-1, 2)),
        ("phantom_match", Fraction(-4, 3)),
    ]
    for name, w_val in cases:
        n = 3 * (1 + w_val)
        ratio = Fraction(-(n + 1), 3)
        ct = -ratio - Fraction(4, 3)
        ce = ratio - Fraction(4, 3)
        assert ct == w_val and ce == -w_val - Fraction(8, 3)
        print(f"  {name:14s}: w={str(w_val):>4}, true={str(ct):>4}, Eq.(2)={str(ce):>5}")


def verify_eq8_dynamics():
    print("\n== 2. Section 5 Eq. (8): Symbolic & 50-digit mpmath Global Analysis ==")
    u = sp.symbols("u", positive=True)
    eps_s = sp.symbols("eps", real=True)
    A_sp = sp.symbols("A", positive=True)
    g_sp = u - sp.log(u)
    rho_u = A_sp / g_sp
    w_sp = sp.simplify(-u * sp.diff(rho_u, u) / (3 * rho_u) - 1)
    wp_sp = sp.simplify(sp.diff(w_sp, u))
    cs2_sp = sp.simplify(sp.diff(w_sp * rho_u, u) / sp.diff(rho_u, u))
    N_sp = sp.expand(-2 * u**2 - u + 2 + (4 * u - 3) * sp.log(u))
    assert sp.simplify(cs2_sp - N_sp / (3 * g_sp * (u - 1))) == 0
    assert sp.simplify(w_sp - (-1 + (u - 1) / (3 * g_sp))) == 0
    assert sp.simplify(wp_sp - (2 - sp.log(u) - 1 / u) / (3 * g_sp**2)) == 0
    print(f"w(u)   = {w_sp}")
    print(f"w'(u)  = {wp_sp}")
    print(f"cs2(u) = {cs2_sp}")

    cs2_laurent = sp.series(cs2_sp.subs(u, 1 + eps_s), eps_s, 0, 3)
    print(f"Laurent cs2(1+eps) = {cs2_laurent}")

    Np_sp = sp.simplify(sp.diff(N_sp, u))
    Npp_sp = sp.factor(sp.diff(N_sp, u, 2))
    print(f"N'(u)  = {Np_sp}")
    print(f"N''(u) = {Npp_sp}")
    max_Np = -5 + 4 * mp.log(mp.mpf(3) / 2)
    assert max_Np < 0
    print(f"N'(3/2) = {mp.nstr(max_Np, 16)} (< 0)")

    # Stationary points satisfy (-1/u)*exp(-1/u) = -exp(-2)
    z0 = mp.lambertw(-mp.exp(-2), k=0)
    zm1 = mp.lambertw(-mp.exp(-2), k=-1)
    u_min = -1 / zm1
    u_max = -1 / z0

    def g_mp(x):
        return x - mp.log(x)

    def w_mp(x):
        return -1 + (x - 1) / (3 * g_mp(x))

    def N_mp(x):
        return -2 * x**2 - x + 2 + (4 * x - 3) * mp.log(x)

    def cs2_mp(x):
        return N_mp(x) / (3 * g_mp(x) * (x - 1))

    w_min = w_mp(u_min)
    w_max = w_mp(u_max)
    assert abs(w_mp(1) + 1) < mp.mpf("1e-45")
    assert abs(w_mp(mp.e) + mp.mpf(2) / 3) < mp.mpf("1e-45")
    assert abs(w_min - (-1 + u_min / (3 * (u_min - 1)))) < mp.mpf("1e-45")
    assert abs(w_max - (-1 + u_max / (3 * (u_max - 1)))) < mp.mpf("1e-45")
    print(f"u_min (W_-1) = {mp.nstr(u_min, 16)}, w_min = {mp.nstr(w_min, 16)}")
    print(f"u_max (W_0)  = {mp.nstr(u_max, 16)}, w_max = {mp.nstr(w_max, 16)}")
    print(f"w(1) = {mp.nstr(w_mp(1), 16)}, w(e) = {mp.nstr(w_mp(mp.e), 16)}")

    assert N_mp(1) == -1
    u0 = mp.findroot(N_mp, mp.mpf("0.77"))
    u1 = mp.findroot(lambda x: cs2_mp(x) - 1, mp.mpf("0.86"))
    assert u0 < u1 < 1
    print(f"u_0 (cs2=0) = {mp.nstr(u0, 16)}, residual={mp.nstr(abs(cs2_mp(u0)), 4)}")
    print(f"u_1 (cs2=1) = {mp.nstr(u1, 16)}, residual={mp.nstr(abs(cs2_mp(u1) - 1), 4)}")

    # Negative/positive controls on sign intervals and finite-difference dp/drho
    assert cs2_mp(mp.mpf("0.5")) < 0
    assert 0 < cs2_mp(mp.mpf("0.82")) < 1
    assert cs2_mp(mp.mpf("0.9")) > 1
    assert cs2_mp(mp.mpf("1.1")) < 0
    for test_u in [mp.mpf("0.78"), mp.mpf("0.82"), mp.mpf("0.9"), mp.mpf("0.99")]:
        assert N_mp(test_u) < 0 and g_mp(test_u) > 1 and (1 - test_u) > 0

    for x in [
        mp.mpf("0.1"),
        u_min,
        mp.mpf("0.5"),
        mp.mpf("0.8"),
        mp.mpf("0.99"),
        mp.mpf("1.01"),
        mp.mpf("2.0"),
        mp.mpf("10.0"),
    ]:
        h_fd = mp.mpf("1e-12")
        rho_p, rho_m = 1 / g_mp(x + h_fd), 1 / g_mp(x - h_fd)
        p_p, p_m = w_mp(x + h_fd) * rho_p, w_mp(x - h_fd) * rho_m
        fd = (p_p - p_m) / (rho_p - rho_m)
        assert abs(fd - cs2_mp(x)) < mp.mpf("1e-12") * max(1, abs(cs2_mp(x)))
    print("Finite-diff dp/drho positive control passed at 8 points (rel err < 1e-12).")

    for lbl, log10D in [
        ("Table 2 rank-5", "-0.351"),
        ("Table 3 Planck (b10)", "-2.3"),
        ("Pre-test D=1000", "3"),
    ]:
        D = mp.power(10, mp.mpf(log10D))
        print(
            f"  {lbl:22s}: D={mp.nstr(D, 8)}, a*=1/D={mp.nstr(1/D, 8)}, "
            f"w(a=1)={mp.nstr(w_mp(D), 10)}"
        )

    eps_val = mp.mpf("1e-4")
    laurent_num = -1 / (3 * eps_val) - mp.mpf(4) / 3 + 2 * eps_val / 3
    print(
        f"  cs2(1+1e-4) exact={mp.nstr(cs2_mp(1 + eps_val), 12)}, "
        f"Laurent={mp.nstr(laurent_num, 12)}"
    )
    print(
        f"  cs2(0.99)={mp.nstr(cs2_mp(mp.mpf('0.99')), 12)}, "
        f"cs2(1.01)={mp.nstr(cs2_mp(mp.mpf('1.01')), 12)}"
    )
    grid10 = [10 ** (-5 + 5 * k / 9) for k in range(10)]
    assert grid10[3] < 1e-3 < grid10[4]
    print(f"  10-pt log grid neighbors of 1e-3: {grid10[3]:.6e}, {grid10[4]:.6e}")


def verify_tables():
    print("\n== 3. Table 2 & Table 3 Arithmetic Consistency Checks ==")
    assert Fraction("644.25") == Fraction("634.25") + 10
    print("  Table 2 rank-5: 634.25 + 10 = 644.25 (matches Fig. 2 10-node tree)")

    cols = [
        (
            "Planck CG",
            Fraction("0.02236"),
            Fraction("0.249"),
            Fraction("0.694"),
            Fraction("0.297"),
            Fraction("0.015"),
            Fraction("0.012"),
            Fraction("0.8246"),
            Fraction("0.820"),
        ),
        (
            "Planck LCDM",
            Fraction("0.04876"),
            Fraction("0.2582"),
            Fraction("0.6788"),
            Fraction("0.3084"),
            Fraction("0.0083"),
            Fraction("0.0083"),
            Fraction("0.8399"),
            Fraction("0.852"),
        ),
        (
            "KiDS CG",
            Fraction("0.0226"),
            Fraction("0.196"),
            Fraction("0.742"),
            Fraction("0.239"),
            Fraction("0.046"),
            Fraction("0.11"),
            Fraction("0.89"),
            Fraction("0.757"),
        ),
        (
            "KiDS LCDM",
            Fraction("0.0401"),
            Fraction("0.207"),
            Fraction("0.738"),
            Fraction("0.253"),
            Fraction("0.066"),
            Fraction("0.12"),
            Fraction("0.85"),
            Fraction("0.737"),
        ),
    ]
    for nm, wb, Oc, h, Om, shi, slo, s8, S8 in cols:
        om_wb = float(wb / (h * h) + Oc)
        om_Ob = float(wb + Oc)
        om_t = float(Om)
        z_wb = (om_wb - om_t) / float(shi if om_wb >= om_t else slo)
        z_Ob = (om_Ob - om_t) / float(shi if om_Ob >= om_t else slo)
        wb_h2 = float(wb * h * h)
        s8_from_m = float(s8) * (om_t / 0.3) ** 0.5
        print(
            f"  {nm:12s}: tab={float(wb):.5f}, tab*h^2={wb_h2:.5f} | "
            f"as omega_b->Om={om_wb:.4f} ({z_wb:+.2f}s) | "
            f"as Omega_b->Om={om_Ob:.4f} ({z_Ob:+.2f}s) | "
            f"Om={om_t:.4f} | s8*sqrt(Om/0.3)={s8_from_m:.4f} vs tab S8={float(S8):.3f}"
        )

    d_lnAs = mp.mpf("3.1217") - mp.mpf("3.0443")
    z_lnAs = d_lnAs / mp.sqrt(mp.mpf("0.0061") ** 2 + mp.mpf("0.0058") ** 2)
    scale = mp.exp(d_lnAs / 2)
    s8_resc = mp.mpf("0.852") / scale
    print(
        f"  ln(10^10 As) diff = {mp.nstr(d_lnAs, 6)}, "
        f"indep-Gauss z = {mp.nstr(z_lnAs, 6)}, "
        f"exp(d/2) = {mp.nstr(scale, 6)}, 0.852/scale = {mp.nstr(s8_resc, 6)}"
    )

    d_cg = mp.mpf("0.820") - mp.mpf("0.757")
    d_lc = mp.mpf("0.852") - mp.mpf("0.737")
    cg_sym = d_cg / mp.hypot(
        (mp.mpf("0.020") + mp.mpf("0.018")) / 2,
        (mp.mpf("0.045") + mp.mpf("0.062")) / 2,
    )
    cg_fac = d_cg / mp.hypot(mp.mpf("0.018"), mp.mpf("0.045"))
    lc_sym = d_lc / mp.hypot(
        mp.mpf("0.016"),
        (mp.mpf("0.038") + mp.mpf("0.031")) / 2,
    )
    lc_fac = d_lc / mp.hypot(mp.mpf("0.016"), mp.mpf("0.038"))
    print(
        f"  S8 CG  1D Gauss: d={mp.nstr(d_cg, 4)}, sym={mp.nstr(cg_sym, 5)}, "
        f"facing={mp.nstr(cg_fac, 5)} (paper: 1.1)"
    )
    print(
        f"  S8 LCDM 1D Gauss: d={mp.nstr(d_lc, 4)}, sym={mp.nstr(lc_sym, 5)}, "
        f"facing={mp.nstr(lc_fac, 5)} (paper: 2.8)"
    )


if __name__ == "__main__":
    verify_section_3_2()
    verify_eq8_dynamics()
    verify_tables()
