"""Independent verification of legacy-7b04ae243188 (Torres Sevilla & Radulovic 2021).

Single-threaded pure-stdlib script checking:
  1. Phase-split q_charge (exact Fraction) with explicit melt fractions f0, f1,
     double-counted comparison, isothermal melting, additive splicing, scale
     invariance (C vs K), and negative/boundary rejections
  2. Per-sphere ideal heat absorption (3D sphere r=0.0125 m vs 2D disc per meter),
     inversion for L and rho at 5000 J
  3. Utilization ratio R: 2D circle area ratio vs 3D sphere/cylinder volume ratio
  4. Hrc scaling (proportional to 1/(rho_s * C_s)) vs Tables 6-7 and implied rho_HTF*C_HTF
  5. Charging efficiency eta = T_AV / T_IN * 100 algebraic identity & Kelvin baseline
"""
from fractions import Fraction as F
import math


def q_charge(m, cps, cpl, L, Tm, T0, T1, f0=None, f1=None):
    if not all(type(x) in (int, F) for x in (m, cps, cpl, L, Tm, T0, T1)):
        raise ValueError("exact rational inputs required")
    if not (m >= 0 and cps > 0 and cpl > 0 and L >= 0):
        raise ValueError("invalid material parameter")
    if T0 > T1:
        raise ValueError("charging requires T0 <= T1")

    def resolve_f(t, f):
        if f is None and t != Tm:
            f = 0 if t < Tm else 1
        if type(f) not in (int, F) or not (0 <= f <= 1):
            raise ValueError("missing or out-of-range melt fraction")
        if (t < Tm and f != 0) or (t > Tm and f != 1):
            raise ValueError("inconsistent melt fraction for temperature")
        return f

    f0, f1 = resolve_f(T0, f0), resolve_f(T1, f1)
    if f1 < f0:
        raise ValueError("decreasing melt fraction during charging")
    qs = m * cps * (min(T1, Tm) - min(T0, Tm))
    ql = m * L * (f1 - f0)
    qliq = m * cpl * (max(T1, Tm) - max(T0, Tm))
    return qs + ql + qliq, qs, ql, qliq


def q_double(m, cps, cpl, L, T0, T1):
    return m * cps * (T1 - T0) + m * cpl * (T1 - T0) + m * L


def expect_error(label, fn):
    try:
        fn()
    except ValueError as exc:
        print(f"  [reject] {label}: {exc}")
    else:
        raise AssertionError(f"Expected ValueError for {label}")


def main():
    print("== 1. Phase-split q_charge (exact Fraction) & splicing/controls ==")
    base = (F(1), F(2000), F(2200), F(200000), F(45))
    tot, qs, ql, qliq = q_charge(*base, F(20), F(90))
    dbl = q_double(F(1), F(2000), F(2200), F(200000), F(20), F(90))
    assert (tot, qs, ql, qliq) == (F(349000), F(50000), F(200000), F(99000))
    assert dbl == F(494000) and dbl - tot == F(145000)
    print(f"  20->90 C (1 kg, C1): Q_s={qs} Q_l={ql} Q_liq={qliq} Q_tot={tot} J | double={dbl} J (excess={dbl-tot} J)")
    print(f"  sub-Tm 20->40 C: {q_charge(*base, F(20), F(40))[0]} J")
    print(f"  20->45 C (f1=0): {q_charge(*base, F(20), F(45), f1=0)}")
    print(f"  45->90 C (f0=1): {q_charge(*base, F(45), F(90), f0=1)}")
    print(f"  isothermal 45->45 (0->1): {q_charge(*base, F(45), F(45), 0, 1)[0]} J")
    for fm in (F(0), F(1, 2), F(1)):
        assert q_charge(*base, F(20), F(45), f1=fm)[0] + q_charge(*base, F(45), F(90), f0=fm)[0] == tot
    shift = F(27315, 100)
    k_tot = q_charge(F(1), F(2000), F(2200), F(200000), F(45) + shift, F(20) + shift, F(90) + shift)[0]
    assert k_tot == tot
    print(f"  splicing verified for f_mid in {{0, 1/2, 1}}; Kelvin invariance={k_tot == tot}")
    expect_error("missing f1 at Tm", lambda: q_charge(*base, F(20), F(45), 0, None))
    expect_error("decreasing f at Tm", lambda: q_charge(*base, F(45), F(45), 1, 0))
    expect_error("inconsistent f0=1 at T0<Tm", lambda: q_charge(*base, F(20), F(90), 1, 1))
    expect_error("cooling T0>T1", lambda: q_charge(*base, F(90), F(20)))

    print("== 2. Per-sphere heat (3D sphere r=0.0125 m vs 2D disc) ==")
    r = 0.0125
    v_sph = (4.0 / 3.0) * math.pi * r**3
    a_disc = math.pi * r**2
    sens = 2000 * 25 + 2200 * 45  # 149000 J/kg
    print(f"  V_sphere = {v_sph:.6e} m^3; sensible(20->90 C) = {sens} J/kg")
    for rho in (600, 1000):
        for L in (10000, 200000, 500000):
            print(f"  rho={rho:4d} L={L:6d} J/kg -> Q_ideal={rho * v_sph * (sens + L):7.1f} J")
    l_need = (5000.0 / (1000.0 * v_sph) - sens) / 1000.0
    rho_need = 5000.0 / (v_sph * (sens + 500000.0))
    print(f"  For 5000 J: at rho=1000 -> L={l_need:.1f} kJ/kg (paper 460); at L=500 kJ/kg -> rho={rho_need:.1f} kg/m^3 (paper 940)")
    print(f"  2D disc (per m depth, rho=600, L=10 kJ/kg) = {600 * a_disc * (sens + 10000):.1f} J")

    print("== 3. Utilization ratio R (2D area vs 3D volume) ==")
    r2d = 323 * math.pi * r**2 / (0.5 * 0.5)
    v_cyl = math.pi * 0.25**2 * 0.5
    r3d = 323 * v_sph / v_cyl
    print(f"  2D: 323*pi*r^2/(0.5*0.5) = {r2d:.6f} (paper 0.6342)")
    print(f"  3D: 323*V_sphere/(pi*0.25^2*0.5) = {r3d:.6f}")

    print("== 4. Hrc scaling (proportional to 1/(rho_s * C_s)) ==")
    hrc_c1 = F(1431, 1000)
    for label, rho, cs, tab in [
        ("CD1 rho=600", 600, 2000, "1.908"),
        ("CD2 rho=1000", 1000, 2000, "1.145"),
        ("CCP1 Cs=1000", 800, 1000, "2.861"),
        ("CCP2 Cs=2200", 800, 2200, "1.301"),
    ]:
        val = hrc_c1 * F(800 * 2000, rho * cs)
        print(f"  {label:14s}: scaled={float(val):.4f} vs table={tab}")
    eps = F(1) - F(6342, 10000)
    implied = hrc_c1 * 800 * 2000 * (1 - eps) / eps
    print(f"  if eps=1-R={eps}: implied rho_HTF*C_HTF={float(implied):.4e} J/(m^3 K) (water ~4.06e6-4.18e6)")

    print("== 5. Efficiency eta = (1 - (T_IN - T_AV)/T_IN)*100 = T_AV/T_IN*100 ==")
    tin = F(36315, 100)
    t0 = F(29315, 100)
    print(f"  baseline T_AV=T0=293.15 K -> eta={float(t0 / tin * 100):.2f} %")
    for code, eta_s in [("C1", "95.63"), ("CE1", "98.22"), ("CE4", "90.57")]:
        eta = F(eta_s)
        tav = eta / 100 * tin
        norm_rise = (tav - t0) / (tin - t0)
        print(f"  {code:3s} eta={eta_s}% -> T_AV={float(tav):.2f} K ({float(tav)-273.15:.2f} C), norm_rise={float(norm_rise):.4f}")


if __name__ == "__main__":
    main()
