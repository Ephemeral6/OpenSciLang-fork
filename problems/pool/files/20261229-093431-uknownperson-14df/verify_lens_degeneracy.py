"""Independent verification of point-mass GW lens mass-redshift degeneracy
and Eq. (21) beat frequency (Biesiada & Harikumar, Universe 2021, 7(12), 502).

Uses Python standard library only (fractions, decimal, math).
"""
from decimal import Decimal, getcontext
from fractions import Fraction
import math

getcontext().prec = 50

GM_SUN_REF = Decimal("1.3271244e20")
GM_SUN_JPL = Decimal("1.32712440041e20")
C_LIGHT = Decimal("299792458")
T_SUN = GM_SUN_REF / (C_LIGHT ** 3)
T_SUN_JPL = GM_SUN_JPL / (C_LIGHT ** 3)


def d_sqrt(x):
    return x.sqrt()


def eq6_bracket_dec(y):
    s = d_sqrt(y * y + 4)
    return y * s / 2 + ((s + y) / (s - y)).ln()


def eq22_bracket_dec(r):
    return (r - 1) / d_sqrt(r) + r.ln()


def mu_pm_dec(y):
    s = d_sqrt(y * y + 4)
    xp = (y + s) / 2
    xm = (y - s) / 2
    return 1 / (1 - xp ** -4), 1 / (1 - xm ** -4)


def mz_invert_float(dt_s, r):
    if not (isinstance(dt_s, (int, float)) and math.isfinite(dt_s) and dt_s > 0.0):
        raise ValueError("dt_obs must be finite and > 0 s")
    if not (isinstance(r, (int, float)) and math.isfinite(r) and r > 1.0):
        raise ValueError("r = |mu+/mu-| must be finite and > 1")
    t_sun = float(T_SUN)
    return dt_s / (2.0 * t_sun * ((r - 1.0) / math.sqrt(r) + math.log(r)))


def main():
    print("=== 1. Constants ===")
    print(f"T_sun (GM=1.3271244e20)    = {float(T_SUN):.16e} s")
    print(f"T_sun (GM=1.32712440041e20)= {float(T_SUN_JPL):.16e} s")
    print(f"Relative diff in T_sun     = {float((T_SUN_JPL - T_SUN) / T_SUN):.3e}")

    print("\n=== 2. Exact rational family y = p - 1/p (sqrt(y^2+4) = p + 1/p) ===")
    for p in [Fraction(2, 1), Fraction(3, 1), Fraction(5, 2), Fraction(4, 1)]:
        y = p - 1 / p
        s = p + 1 / p
        assert s * s == y * y + 4
        xp, xm = (y + s) / 2, (y - s) / 2
        assert xp == p and xm == -1 / p and xp * xm == -1
        mup = 1 / (1 - xp ** -4)
        mum = 1 / (1 - xm ** -4)
        r = abs(mup / mum)
        assert r == p ** 4
        alg6 = y * s / 2
        alg22 = (r - 1) / (p ** 2)
        log_arg6 = (s + y) / (s - y)
        assert alg6 == Fraction(1, 2) * alg22
        assert log_arg6 == p ** 2 and log_arg6 ** 2 == r
        print(
            f"p={p}: y={y}, x+={xp}, x-={xm}, mu+={mup}, mu-={mum}, "
            f"r={r}, signed={mup/mum}, alg6={alg6}, alg22={alg22}, log_arg6={log_arg6}"
        )

    print("\n=== 3. High-precision (50-digit) vs float64 Eq.(6) vs 0.5*Eq.(22) ===")
    max_rel_dec = Decimal(0)
    max_rel_f64 = 0.0
    worst_y_f64 = None
    for ys in ["0.0001", "0.001", "0.0267", "0.1", "0.5", "1.0", "1.5", "2.0", "3.0", "5.0"]:
        y_d = Decimal(ys)
        mp_d, mm_d = mu_pm_dec(y_d)
        r_d = abs(mp_d / mm_d)
        b6_d = eq6_bracket_dec(y_d)
        b22_d = eq22_bracket_dec(r_d)
        rel_d = abs(b6_d - b22_d / 2) / b6_d
        max_rel_dec = max(max_rel_dec, rel_d)
        y_inv_d = r_d ** Decimal("0.25") - r_d ** Decimal("-0.25")
        assert abs(y_inv_d - y_d) < Decimal("1e-45")

        y_f = float(ys)
        s_f = math.sqrt(y_f * y_f + 4.0)
        xp_f, xm_f = (y_f + s_f) / 2.0, (y_f - s_f) / 2.0
        mp_f, mm_f = 1.0 / (1.0 - xp_f ** -4), 1.0 / (1.0 - xm_f ** -4)
        r_f = abs(mp_f / mm_f)
        b6_f = y_f * s_f / 2.0 + math.log((s_f + y_f) / (s_f - y_f))
        b22_f = (r_f - 1.0) / math.sqrt(r_f) + math.log(r_f)
        rel_f = abs(b6_f - 0.5 * b22_f) / b6_f
        if rel_f > max_rel_f64:
            max_rel_f64 = rel_f
            worst_y_f64 = ys
        print(
            f"y={ys:<6} r={float(r_d):<14.10g} rel_dec={float(rel_d):.2e} rel_f64={rel_f:.2e}"
        )
    print(f"Max rel diff (50-digit Decimal): {float(max_rel_dec):.2e}")
    print(f"Max rel diff (float64):          {max_rel_f64:.2e} at y={worst_y_f64}")

    print("\n=== 4. Positive example & exact degeneracy family (y=3/2, r=16) ===")
    y32 = Decimal("1.5")
    b6_32 = eq6_bracket_dec(y32)
    dt_ref = 4 * T_SUN * Decimal("2e6") * b6_32
    print(f"y=3/2, M_z=2e6 Msun -> dt_obs = {float(dt_ref):.16f} s")
    print(f"Inverted M_z (float64)        = {mz_invert_float(float(dt_ref), 16.0):.10f} Msun")
    for ml, zl in [(2e6, 0.0), (1e6, 1.0), (5e5, 3.0), (4e5, 4.0)]:
        mz_d = Decimal(str(ml)) * (1 + Decimal(str(zl)))
        dt_pair = 4 * T_SUN * mz_d * b6_32
        assert dt_pair == dt_ref
        print(f"  (Ml={ml:g}, zl={zl:g}) -> Mz={float(mz_d):.1f}, dt={float(dt_pair):.14f} s, r=16")

    print("\n=== 5. Negative controls & domain rejections ===")
    dt_f = float(dt_ref)
    print(f"dt passed in days (dt/86400) -> {mz_invert_float(dt_f / 86400.0, 16.0):.12f} Msun (factor 1/86400)")
    print(f"dt/(1+zl) passed (zl=1)      -> {mz_invert_float(dt_f / 2.0, 16.0):.10f} Msun (returns Ml)")
    print(f"Label swap r=1/16 bracket22  = {float(eq22_bracket_dec(Decimal(1)/Decimal(16))):.15f}")
    print(f"Normal r=16 bracket22        = {float(eq22_bracket_dec(Decimal(16))):.15f}")
    for bad in [(dt_f, 1.0), (dt_f, 1.0 / 16.0), (dt_f, -16.0), (0.0, 16.0), (-dt_f, 16.0), (float("nan"), 16.0), (dt_f, float("inf"))]:
        try:
            mz_invert_float(*bad)
            raise AssertionError(f"Should have rejected {bad}")
        except ValueError as exc:
            print(f"  rejected {bad} -> {exc}")

    print("\n=== 6. Fig. 1 parameters (Ml=1e6 Msun, zl=1, dt=2.1 s) ===")
    target = Decimal("2.1") / (4 * T_SUN * Decimal("2e6"))
    # Newton's method: d/dy [eq6_bracket(y)] = sqrt(y^2 + 4)
    y_fig = Decimal("0.03")
    for _ in range(30):
        fy = eq6_bracket_dec(y_fig) - target
        dfy = d_sqrt(y_fig * y_fig + 4)
        y_fig -= fy / dfy
    mp_fig, mm_fig = mu_pm_dec(y_fig)
    r_fig = abs(mp_fig / mm_fig)
    y_check = r_fig ** Decimal("0.25") - r_fig ** Decimal("-0.25")
    mz_fig_dec = Decimal("2.1") / (2 * T_SUN * eq22_bracket_dec(r_fig))
    mz_fig_f64 = mz_invert_float(2.1, float(r_fig))
    print(f"y (50-digit)           = {float(y_fig):.16f}")
    print(f"y_of_r(r) (50-digit)   = {float(y_check):.16f}")
    print(f"r = |mu+/mu-|          = {float(r_fig):.16f}")
    print(f"back-solved Mz (dec50) = {float(mz_fig_dec):.10f} Msun")
    print(f"back-solved Mz (f64)   = {mz_fig_f64:.10f} Msun")
    for f_hz in [1e-4, 1e-3, 1e-2, 0.1, 1.0]:
        w = 8 * Decimal(str(math.pi)) * T_SUN * Decimal("2e6") * Decimal(str(f_hz))
        print(f"  wave parameter w(f={f_hz:g} Hz) = {float(w):.3f}")

    print("\n=== 7. Eq. (21) beat frequency & frame-mixing check ===")
    m1, m2, zs = Decimal("30"), Decimal("20"), Decimal("2")
    mc_src = ((m1 * m2) ** Decimal("0.6")) / ((m1 + m2) ** Decimal("0.2"))
    mc_obs = mc_src * (1 + zs)
    pi = Decimal("3.14159265358979323846264338327950288419716939937510")
    f_obs = Decimal("0.1")
    w_obs = 2 * pi * f_obs
    dt_b = Decimal("2.1")
    mt_obs = mc_obs * T_SUN
    mt_src = mc_src * T_SUN
    exp53 = Decimal(5) / Decimal(3)
    exp113 = Decimal(11) / Decimal(3)
    exp83 = Decimal(8) / Decimal(3)
    dfdt_std = (Decimal(96) / 5) * (pi ** exp83) * (mt_obs ** exp53) * (f_obs ** exp113)
    dwdt_std = 2 * pi * dfdt_std
    dwdt_paper = (Decimal(192) / 5) * (mt_obs ** exp53) * ((w_obs / 2) ** exp113)
    wb_derived = Decimal("0.5") * dwdt_paper * dt_b
    wb_printed = (Decimal(96) / 5) * mt_obs * ((w_obs / 2) ** exp113) * dt_b
    wb_mixed = (Decimal(96) / 5) * (mt_src ** exp53) * ((w_obs / 2) ** exp113) * dt_b
    w_src = w_obs * (1 + zs)
    dwdt_src = (Decimal(192) / 5) * (mt_src ** exp53) * ((w_src / 2) ** exp113)
    print(f"Mc_src = {float(mc_src):.15f} Msun")
    print(f"Mc_obs = (1+zs)*Mc_src = {float(mc_obs):.15f} Msun")
    print(f"dwdt_paper / (2pi*dfdt_std) = {float(dwdt_paper / dwdt_std):.15f}")
    print(f"omega_b derived (M^(5/3))   = {float(wb_derived):.15e} rad/s")
    print(f"omega_b printed (M^1)       = {float(wb_printed):.15e} rad/s")
    print(f"printed / derived           = {float(wb_printed / wb_derived):.15f}")
    print(f"Mt_obs^(-2/3) [s^(-2/3)]    = {float(mt_obs ** (Decimal(-2)/Decimal(3))):.15f}")
    print(f"wb_derived / wb_mixed       = {float(wb_derived / wb_mixed):.15f}")
    print(f"(1+zs)^(5/3) = 3^(5/3)      = {float((1 + zs) ** exp53):.15f}")
    print(f"dw_s/dt_s / (1+zs)^2        = {float(dwdt_src / ((1 + zs) ** 2)):.15e} rad/s^2")
    print(f"dw_obs/dt_obs (Mcz, w_obs)  = {float(dwdt_paper):.15e} rad/s^2")


if __name__ == "__main__":
    main()
