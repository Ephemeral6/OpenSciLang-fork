"""Independent verification of Eq. (10) -> Eq. (11) factor-of-2 discrepancy
and constant-roughness special case in Maggiolo, Picano, and Toschi,
arXiv:2107.11149v1 (Phys. Rev. E 104, 045103, 2021).

No author code is imported or executed.
"""
from __future__ import annotations

from fractions import Fraction as F
import math

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp


def section_symbolic() -> None:
    print("=== 1. Symbolic Derivation (SymPy) ===")
    t, t0, mu1, dp0, K, C, C0, pc, m0, Mpar = sp.symbols(
        "t t0 mu1 dp0 K C C0 pc m0 Mpar", positive=True
    )
    tstar = sp.Symbol("tstar", nonnegative=True)
    m = sp.Function("m")
    Cfun = sp.Function("Cfun")

    # Eq. (10) in paper: dm/dt = (K*/m) * (dp0/mu1) * (1 - p_{c,eff}(t)/dp0)
    # With p_{c,eff}(t) = C(t)*pc, dp0 = C0*pc, t* = t/t0, t0 = mu1/dp0:
    rhs_dimless = K / m(tstar) * (1 - Cfun(tstar) / C0)
    # Multiply by 2*m(tstar) -> d(m^2)/dt*
    dm2_dtstar = sp.simplify(2 * m(tstar) * rhs_dimless)
    print("d(m^2)/dt* from Eq.(10):", dm2_dtstar)

    # Constant roughness C(t*) = C, exact solution with m(0) = m0
    ode_const = sp.Eq(sp.diff(m(tstar), tstar), K / m(tstar) * (1 - C / C0))
    m_const_sol = sp.sqrt(m0**2 + 2 * K * (1 - C / C0) * tstar)
    residual_const = sp.simplify(ode_const.lhs.subs(m(tstar), m_const_sol).doit() - ode_const.rhs.subs(m(tstar), m_const_sol))
    print("Exact E1: m(t*)^2 =", sp.expand(m_const_sol**2))
    print("ODE substitution residual for E1:", residual_const)
    assert residual_const == 0

    # Eq. (11) literal RHS for constant C
    eq11_rhs = K * (1 - C / C0) * tstar
    ratio_delta_m2 = sp.simplify((m_const_sol**2 - m0**2) / eq11_rhs)
    ratio_total_m2 = sp.simplify(m_const_sol**2 / eq11_rhs)
    print("(m^2 - m0^2) / Eq.(11)_RHS =", ratio_delta_m2)
    print("m^2 / Eq.(11)_RHS =", ratio_total_m2)
    assert ratio_delta_m2 == 2

    # Breakthrough time E2 for 0 < m0 < Mpar, C < C0
    tb_expr = sp.solve(sp.Eq(m_const_sol**2, Mpar**2), tstar)[0]
    tb_opp = tb_expr.subs(C, 1)
    tb_ali = tb_expr.subs(C, 2)
    ratio_tb = sp.simplify(tb_ali / tb_opp)
    print("E2: tb* =", sp.factor(tb_expr))
    print("E3: tb*(C=2)/tb*(C=1) =", ratio_tb)
    assert sp.simplify(ratio_tb - (C0 - 1) / (C0 - 2)) == 0

    # Check high-driving sign of ratio - 1 for C0 > 2
    diff_ratio = sp.together(ratio_tb - 1)
    print("E3 - 1 =", diff_ratio, "(strictly > 0 for all C0 > 2)")


def section_numerical() -> None:
    print("\n=== 2. Independent Numerical ODE Integration (SciPy solve_ivp RK45) ===")

    def integrate_eq10(Kval: float, Cfunc, C0val: float, m0val: float, T: float):
        sol = solve_ivp(
            lambda s, y: [Kval * (1.0 - Cfunc(s) / C0val) / y[0]],
            (0.0, T),
            [m0val],
            method="RK45",
            rtol=1e-12,
            atol=1e-14,
            max_step=0.05,
        )
        assert sol.success, sol.message
        return float(sol.y[0, -1])

    # Positive control 1: constant C=1, C0=3, K*=1, m0=0.1, T=10
    Kval, Cval, C0val, m0val, T = 1.0, 1.0, 3.0, 0.1, 10.0
    m_num = integrate_eq10(Kval, lambda s: Cval, C0val, m0val, T)
    a = Kval * (1.0 - Cval / C0val)
    m_exact = math.sqrt(m0val**2 + 2.0 * a * T)
    eq11_rhs = a * T
    m_eq11 = math.sqrt(eq11_rhs)
    print(f"[Pos 1] Constant C=1, C0=3, K*=1, m0=0.1, T=10:")
    print(f"  solve_ivp m(10)       = {m_num:.15f}")
    print(f"  E1 exact m(10)        = {m_exact:.15f}")
    print(f"  |num - exact|         = {abs(m_num - m_exact):.3e}")
    print(f"  Eq.(11) sqrt(a*T)     = {m_eq11:.15f}")
    print(f"  (m^2 - m0^2)/Eq11_RHS = {(m_num**2 - m0val**2) / eq11_rhs:.15f}")
    print(f"  m^2 / Eq11_RHS        = {m_num**2 / eq11_rhs:.15f}")
    assert abs(m_num - m_exact) < 1e-11

    # Positive control 2: Lucas-Washburn limit C=0, m0=0.5, T=8
    m_lw = integrate_eq10(1.0, lambda s: 0.0, 3.0, 0.5, 8.0)
    m_lw_exact = math.sqrt(0.25 + 2.0 * 8.0)
    print(f"[Pos 2] Lucas-Washburn C=0, m0=0.5, K*=1, T=8:")
    print(f"  solve_ivp m(8)        = {m_lw:.15f}")
    print(f"  exact sqrt(0.25+16)   = {m_lw_exact:.15f}")
    print(f"  |num - exact|         = {abs(m_lw - m_lw_exact):.3e}")
    print(f"  (m^2 - m0^2)/Eq11_RHS = {(m_lw**2 - 0.25) / 8.0:.15f}")
    assert abs(m_lw - m_lw_exact) < 1e-11

    # Positive control 3: time-varying saturating C(t*) = 1 + 0.5*(1 - exp(-t*/5))
    def C_var(s: float) -> float:
        return 1.0 + 0.5 * (1.0 - math.exp(-s / 5.0))

    Kv, C0v, m0v, Tv = 1.2, 3.0, 0.2, 12.0
    m_var = integrate_eq10(Kv, C_var, C0v, m0v, Tv)
    int_val, int_err = quad(lambda s: 1.0 - C_var(s) / C0v, 0.0, Tv, epsabs=1e-14, epsrel=1e-13)
    eq11_var = Kv * int_val
    m_var_exact = math.sqrt(m0v**2 + 2.0 * eq11_var)
    print(f"[Pos 3] Time-varying C(t*)=1+0.5*(1-exp(-t*/5)), C0=3, K*=1.2, m0=0.2, T=12:")
    print(f"  solve_ivp m(12)       = {m_var:.15f}")
    print(f"  exact sqrt(m0^2+2I)   = {m_var_exact:.15f}")
    print(f"  |num - exact|         = {abs(m_var - m_var_exact):.3e} (quad err {int_err:.2e})")
    print(f"  (m^2 - m0^2)/Eq11_RHS = {(m_var**2 - m0v**2) / eq11_var:.15f}")
    assert abs(m_var - m_var_exact) < 1e-11

    # Negative control 1: non-growth branch C = C0 and C > C0
    m_eq = integrate_eq10(1.0, lambda s: 2.0, 2.0, 0.5, 5.0)
    print(f"[Neg 1a] C=C0=2, m0=0.5, T=5: m(5) = {m_eq:.15f} (unchanged, dm/dt*=0)")
    assert abs(m_eq - 0.5) < 1e-14
    t_zero = 0.5**2 / (2.0 * 1.0 * (2.5 / 2.0 - 1.0))
    m_dec = integrate_eq10(1.0, lambda s: 2.5, 2.0, 0.5, 0.4)
    m_dec_exact = math.sqrt(0.5**2 + 2.0 * 1.0 * (1.0 - 2.5 / 2.0) * 0.4)
    print(f"[Neg 1b] C=2.5>C0=2, m0=0.5, T=0.4: m(0.4) = {m_dec:.15f} (exact {m_dec_exact:.15f}), hits m=0 at t*={t_zero:.6f}")
    assert abs(m_dec - m_dec_exact) < 1e-11


def section_exact_ratios() -> None:
    print("\n=== 3. Exact Rational Checks (E2, E3, Three Regimes, Domain Guards) ===")

    def tb_exact(Mpar: F, Kstar: F, Cval: F, C0val: F, m0: F) -> F | None:
        if Kstar <= 0 or C0val <= 0 or Cval < 0 or not (0 < m0 <= Mpar):
            raise ValueError("Out of domain")
        if m0 == Mpar:
            return F(0)
        if Cval >= C0val:
            return None
        return (Mpar**2 - m0**2) / (2 * Kstar * (1 - Cval / C0val))

    def tb_lim(Mpar: F, Kstar: F, Cval: F, C0val: F) -> F | None:
        if Cval >= C0val:
            return None
        return Mpar**2 / (2 * Kstar * (1 - Cval / C0val))

    def tb_eq11_lim(Mpar: F, Kstar: F, Cval: F, C0val: F) -> F | None:
        if Cval >= C0val:
            return None
        return Mpar**2 / (Kstar * (1 - Cval / C0val))

    # Finite m0 checks
    assert tb_exact(F(4), F(1), F(1), F(3), F(1)) == F(45, 4)
    assert tb_exact(F(4), F(1), F(2), F(3), F(1)) == F(45, 2)
    assert tb_exact(F(4), F(1), F(2), F(3), F(1)) / tb_exact(F(4), F(1), F(1), F(3), F(1)) == F(2)
    assert tb_exact(F(4), F(1), F(2), F(2), F(1)) is None
    assert tb_exact(F(4), F(1), F(2), F(1), F(1)) is None
    assert tb_exact(F(4), F(1), F(1), F(3), F(4)) == F(0)
    print("Finite m0=1, Mpar=4, K*=1, C0=3: tb*(C=1)=45/4, tb*(C=2)=45/2, ratio=2")

    # Negative control 2: out-of-range m0=5 > Mpar=4
    naive_e2 = (F(4)**2 - F(5)**2) / (2 * F(1) * (1 - F(1) / F(3)))
    print(f"[Neg 2] Unchecked E2 at Mpar=4, m0=5, K*=1, C=1, C0=3 gives unphysical {naive_e2}")
    assert naive_e2 == F(-27, 4)

    # m0 -> 0+ table
    print("C0 | tb*_opp(Eq10) | tb*_ali(Eq10) | tb*_opp(Eq11) | ratio ali/opp | (C0-1)/(C0-2)")
    for C0v in [F(1), F(3, 2), F(2), F(3), F(4), F(10)]:
        opp = tb_lim(F(4), F(1), F(1), C0v)
        ali = tb_lim(F(4), F(1), F(2), C0v)
        opp11 = tb_eq11_lim(F(4), F(1), F(1), C0v)
        r = (ali / opp) if (opp is not None and ali is not None) else None
        cf = ((C0v - 1) / (C0v - 2)) if C0v > 2 else None
        if r is not None:
            assert r == cf
        print(f"{str(C0v):>3} | {str(opp):>13} | {str(ali):>13} | {str(opp11):>13} | {str(r):>13} | {str(cf)}")

    # K* invariance
    for Kv in [F(1, 7), F(1), F(5)]:
        r = tb_lim(F(4), Kv, F(2), F(3)) / tb_lim(F(4), Kv, F(1), F(3))
        assert r == F(2)
    print("K* invariance verified at C0=3 for K* in {1/7, 1, 5}: ratio = 2")

    # Crystal-like (Mpar=6) vs Crystal-like* (Mpar=4) scaling factor
    print("Crystal-like (Mpar=6) vs Crystal-like* (Mpar=4) Mpar^2 ratio (m0->0+):", F(6)**2 / F(4)**2, "=", float(F(6)**2 / F(4)**2))


def section_table1() -> None:
    print("\n=== 4. Table I Arithmetic Check (arXiv:2107.11149v1, p. 5) ===")
    rows = [
        ("Random", F(3, 100), 33, F(93, 10), F(36, 10), 6, 42),
        ("Random", F(6, 100), 16, F(76, 10), F(22, 10), 6, 42),
        ("Random", F(10, 100), 10, F(69, 10), F(15, 10), 6, 42),
        ("Crystal-like", F(3, 100), 32, F(16), F(2), 6, 32),
        ("Crystal-like", F(6, 100), 16, F(8), F(2), 6, 16),
        ("Crystal-like*", F(6, 100), 16, F(4), F(4), 4, 16),
    ]
    print("Case          | zeta | 1/zeta exact | tbl | ell_d | 1/(zeta*ell_d) | tbl")
    for name, z, invz_tbl, ld, invzld_tbl, mpar, mperp in rows:
        invz = 1 / z
        invzld = 1 / (z * ld)
        print(f"{name:<13} | {float(z):4.2f} | {float(invz):12.3f} | {invz_tbl:>3} | {float(ld):5.1f} | {float(invzld):14.4f} | {float(invzld_tbl):4.1f}")
    # Check exact fraction 1/16, 1/32
    print("Using exact zeta=1/32, ld=16 -> 1/(zeta*ld) =", 1 / (F(1, 32) * 16))
    print("Using exact zeta=1/16, ld=8  -> 1/(zeta*ld) =", 1 / (F(1, 16) * 8))
    print("Using exact zeta=1/16, ld=4  -> 1/(zeta*ld) =", 1 / (F(1, 16) * 4))
    print("42 * 28.6 =", float(F(42) * F(286, 10)), "(note: literal '1200' is NOT in arXiv:2107.11149v1)")


if __name__ == "__main__":
    section_symbolic()
    section_numerical()
    section_exact_ratios()
    section_table1()
    print("\nALL CHECKS PASSED")
