#!/usr/bin/env python3
"""Independent pure-stdlib verification of Zhang et al. (2025), The Cryosphere
19, 4487-4498 (doi:10.5194/tc-19-4487-2025) and Zenodo 15831881
(polim1.2-iceDetachment.zip, data_velocity_bdry.zip).

Zero third-party dependencies. Author MATLAB code is never executed.
"""

from fractions import Fraction as F
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def main():
    rho_tab, g_tab = F("910"), F("9.81")
    rho_code, g_code = F("900"), F("9.8")
    n = 3
    A_tab_s = 3.17e-24
    SPY = 31_536_000
    HPY = 365 * 24
    A_code_yr = 1e-16
    eps_c = 0.1
    tau_c = 5_000_000.0
    tau_min = 2.5
    de_crit = 3.171e-9

    print("=== 1. Glen's Flow Law & Plastic Weakening Unit Bug (Eqs. 3, 5, 12) ===")
    eta = lambda s: 0.5 * (A_tab_s ** -1) * (s ** (1 - n))
    edot = lambda s: A_tab_s * (s ** n)
    e200, e400, e1000 = eta(200e3), eta(400e3), eta(1000e3)
    check(abs(e400 / e200 - 0.25) < 1e-12 and abs(e1000 / e200 - 0.04) < 1e-12, "shear-thinning")
    print(f"  eta(200kPa)={e200:.3e} Pa s, eta(400kPa)={e400:.3e} ({e400/e200:.2f}x), eta(1000kPa)={e1000:.3e} ({e1000/e200:.2f}x)")
    print(f"  Eq.(12) init (eps_p=0) = {tau_c/1e3:.0f} kPa (vs Sect. 5.2 300-500 kPa)")
    for sk in (300.0, 430.0):
        sp = sk * 1e3
        ed = edot(sp)
        ey = A_code_yr * (sp ** n)
        td = (eps_c / ed) / 86400.0
        rat = ey / de_crit
        ty = max(tau_c - (tau_c - tau_min) * rat, tau_min)
        check(ty == tau_min and td > 4.0, "weakening bug")
        print(f"  sigma={sk:.0f} kPa: edot={ed:.3e} s^-1 ({ey:.3f} yr^-1), t_fail={td:.2f} d, code ratio={rat:.3e} -> tau_y={ty:.1f} Pa ({sp/ty:,.0f}x drop)")
    print(f"  Mismatch factor: eps_c/de_crit={eps_c/de_crit:.4e} (SPY) | 1-s strain={(eps_c*SPY)/de_crit:.4e} (SPY^2)")

    print("\n=== 2. Basal Sliding Eq. (13) vs Iken's Bound Eq. (14) ===")
    tb_fn = lambda b, u, ty: u / (1.0 / b + u / ty)
    dtb_fn = lambda b, u, ty: b / ((1.0 + b * u / ty) ** 2)
    for b in (10.0, 200.0, 1500.0):
        for ty in (2.5, 430_000.0):
            for u in (1.0, 1e3, 1e6, 1e9):
                check(0.0 < tb_fn(b, u, ty) < ty and dtb_fn(b, u, ty) > 0.0, "Eq. 13 bound")
    rg_tab = float(rho_tab * g_tab)
    rg_code = float(rho_code * g_code)
    m_true, m_bug = 1.002845, 1.424254
    for lbl, Hv in (("H=63.247 m (init mean)", 63.247333), ("H_min=1.0 m (floor)", 1.0)):
        Nm = rg_tab * Hv * m_true
        print(f"  {lbl}: N*m_true={Nm:,.1f} Pa | max |tb|/(N*m) @2.5Pa < {2.5/Nm:.3e} (@430kPa < {430e3/Nm:.3f}) | ratio=1e3 needs {1e3*Nm:.3e} Pa")
    print(f"  plot_ikenbound.m slope1 3x bug: m_max {m_true:.6f} -> {m_bug:.6f} (+{(m_bug/m_true-1)*100:.2f}%)")

    print("\n=== 3. Velocity Unit & Figure Consistency (Figs. 5, 7) ===")
    f5_max_myr = 5.0e8
    cl_myr = 72_000.0 * HPY
    print(f"  Fig.5b top={f5_max_myr:.1e} m/yr ({f5_max_myr/HPY:,.0f} m/h = {f5_max_myr/SPY:.2f} m/s) vs claimed 20 m/s = 72,000 m/h = {cl_myr:.3e} m/yr (+{(cl_myr/f5_max_myr-1)*100:.1f}%)")
    print(f"  Fig.7 8,760x mismatch: 90,000 m/h = {90_000*HPY:.3e} m/yr; 500 m/yr = {500/HPY:.4f} m/h")
    time_in = [10, 11, 13, 20]
    print(f"  timeIn={time_in} -> offsets {[t-time_in[0] for t in time_in]} (labeled t0, t0+dt, t0+2dt, t0+3dt)")

    print("\n=== 4. Constants & Robin Inversion Eqs. (9)-(10) ===")
    print(f"  rho_i*g: Table 1={rg_tab:.1f} vs params.m={rg_code:.1f} Pa/m ({(rg_code/rg_tab-1)*100:+.2f}%)")
    bi, uN, uD, pe = 250.0, 400.0, 300.0, 1.5
    ab = (bi / (uD ** pe)) * ((uN ** pe - uD ** pe) / (uN ** 2 - uD ** 2))
    eq9 = bi + ab * (uN ** 2 - uD ** 2)
    mult = bi * ((uN / uD) ** pe)
    check(abs(eq9 - mult) < 1e-12, "Robin cancellation")
    print(f"  Eq.(9)-(10) cancellation: {eq9:.6f} == {mult:.6f}")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
