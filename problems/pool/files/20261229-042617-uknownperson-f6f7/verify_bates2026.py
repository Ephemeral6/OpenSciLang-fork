"""Independent pure-stdlib verification script for legacy-8d39a9a736ca (Bates et al. 2026, BG 23, 7253-7288).

No author code is executed. Pure Python standard library (fractions, math).
"""

from fractions import Fraction
import math


def k_be_true(th_deg, chi=1.0):
    th = math.radians(th_deg)
    return math.sqrt(chi * chi + math.tan(th) ** 2) / (chi + 1.774 * ((chi + 1.182) ** -0.733))


def k_be_print(th_deg, chi=1.0):
    th = math.radians(th_deg)
    return (math.sqrt(chi * chi) + math.tan(th) ** 2) / (chi + 1.774 * ((chi + 1.182) ** -0.733))


def omega0(lai, fc, chi=1.0):
    k0 = k_be_true(0.0, chi)
    f_loc = lai / fc
    return -math.log(fc * math.exp(-k0 * f_loc) + (1.0 - fc)) / (k0 * f_loc)


def main():
    print("== [1] Appendix A4: Eqs. (A10), (A11), (A12) ==")
    tc, ts = 298.0, 315.0
    for fc in (0.2, 0.5, 0.8):
        tr = (fc * tc ** 4 + (1.0 - fc) * ts ** 4) ** 0.25
        print(f"  Eq.(A10) fc={fc:.1f}: true={tr:.2f} K vs printed={tc:.2f} K (err={tc-tr:+.2f} K)")

    k0 = k_be_true(0.0, 1.0)
    for fc, lai, lbl in [(0.25, 1.0, "sugar_beet"), (0.20, 1.5, "potato"), (1.0, 3.0, "wheat_ctrl")]:
        om = omega0(lai, fc)
        f_py = 1.0 - math.exp(-k0 * om * (lai / fc))
        f_a11 = 1.0 - math.exp(-k0 * lai)
        f_nv = 1.0 - math.exp(-k0 * om * lai)
        print(f"  Eq.(A11) {lbl:10s}: pyTSEB={f_py:.4f} lit={f_a11:.4f} ({100*(f_a11/f_py-1):+.1f}%) naive={f_nv:.4f} ({100*(f_nv/f_py-1):+.1f}%)")

    # T_s bias at fc=0.25, LAI=1.0, T_RAD=308 K, Tc=298 K
    f_py = 1.0 - math.exp(-k0 * omega0(1.0, 0.25) * 4.0)
    f_a11 = 1.0 - math.exp(-k0 * 1.0)
    ts_py = ((308.0 ** 4 - f_py * tc ** 4) / (1.0 - f_py)) ** 0.25
    ts_a11 = ((308.0 ** 4 - f_a11 * tc ** 4) / (1.0 - f_a11)) ** 0.25
    print(f"  Ts bias (fc=0.25, LAI=1.0): pyTSEB={ts_py:.2f} K vs Eq.(A11)={ts_a11:.2f} K ({ts_a11-ts_py:+.2f} K)")

    for th in (0.0, 30.0, 45.0, 60.0, 75.0):
        kt, kp = k_be_true(th), k_be_print(th)
        print(f"  Eq.(A12) theta={th:4.1f}: true={kt:.4f} print={kp:.4f} ({100*(kp/kt-1):+.2f}%)")

    print("\n== [2] Resistance network: Eqs. (A7), (A8) ==")
    b, c, dT = 0.012, 0.0025, -3.0
    u_star = (c / b) * (abs(dT) ** (1.0 / 3.0))
    rs_unclamped = 1.0 / (c * (-(abs(dT) ** (1.0 / 3.0))) + b * 0.20)
    rs_clamped = 1.0 / (b * 0.20)
    print(f"  Eq.(A7) dT=-3 K: pole u_s*={u_star:.4f} m/s; at u_s=0.20: unclamped={rs_unclamped:.1f} vs clamped={rs_clamped:.1f} s/m")
    print("  Eq.(A8): dim(u_d0)=L T^-1 != dim(z_0M)=L")

    print("\n== [3] Mixed log/ln bases & unbounded f_g ==")
    print(f"  1/ln(10) = {1.0/math.log(10.0):.6f} ({100*(1.0/math.log(10.0)-1):+.2f}%)")
    fg_ex = (-math.log(1.0 - 0.90)) / (-math.cos(math.radians(20.0)) * math.log(0.15))
    print(f"  unbounded f_g(FVC=0.90, GF=0.15, 20 deg) = {fg_ex:.3f} (> 1.0)")

    print("\n== [4] Latent-heat Squeeze Theorem & Table D2/D3 vs Fig. 9/11 ==")
    lam = lambda T: (2.501 - 0.002361 * T) * 1e6 / 3600.0
    print(f"  Lambda(T): 2021 [{lam(25.9):.2f}, {lam(15.4):.2f}], 2022 [{lam(31.7):.2f}, {lam(15.3):.2f}], 2023 [{lam(24.8):.2f}, {lam(6.6):.2f}] W m^-2/(mm h^-1)")
    print(f"  Sugar Beet Open PAI+fg: LE=60.03 -> phys ET={60.03/lam(20):.3f} mm/h vs Fig.11 0.15 mm/h ({100*(0.15/(60.03/lam(20))-1):+.1f}%)")
    print(f"  Potato Open OG NoSen:   LE=105.82 -> phys ET={105.82/lam(20):.3f} mm/h vs Fig.9 0.11 mm/h (implied lambda={3600*105.82/0.11/1e6:.2f} MJ/kg > ice subl 2.83)")

    print("\n== [5] Table D1 Humidity [3.8, 13.6] check ==")
    # Magnus formula saturation vapor pressure (hPa)
    es = lambda T: 6.1094 * math.exp(17.625 * T / (T + 243.04))
    def td_from_ea(ea):
        g = math.log(ea / 6.1094)
        return 243.04 * g / (17.625 - g)
    # Check extreme T/Hum pairs from Table D1: (16.1, 8.1), (31.7, 10.7), (6.6, 3.8), (24.3, 11.5)
    for T, hum in [(6.6, 3.8), (16.1, 8.1), (24.3, 11.5), (31.7, 10.7)]:
        ea_if_rh = es(T) * (hum / 100.0)
        td = td_from_ea(ea_if_rh)
        rh_if_hpa = 100.0 * hum / es(T)
        # abs humidity g/m^3 -> ea (hPa) = rho_v * (T+273.15) / 216.7
        ea_if_gm3 = hum * (T + 273.15) / 216.7
        rh_if_gm3 = 100.0 * ea_if_gm3 / es(T)
        print(f"  T={T:4.1f}C val={hum:4.1f}: as %RH -> Td={td:+.1f}C VPD={es(T)-ea_if_rh:.1f}hPa | as hPa -> RH={rh_if_hpa:.1f}% | as g/m^3 -> RH={rh_if_gm3:.1f}%")

    print("\n== [6] FAO-56 daily Eq.(C3) vs ASCE hourly (Cn=37, Cd=0.24) ==")
    T, u2, vpd, rng_w = 22.5, 1.5, 1.37, 450.0
    delta = 4098.0 * (0.6108 * math.exp(17.27 * T / (T + 237.3))) / ((T + 237.3) ** 2)
    gamma = 0.0665
    rng_mjh = rng_w * 3600.0 / 1e6
    et_c3_hr = (0.408 * delta * rng_mjh + gamma * (900.0 / (T + 273.0)) * u2 * vpd) / (delta + gamma * (1.0 + 0.34 * u2))
    et_asce = (0.408 * delta * rng_mjh + gamma * (37.0 / (T + 273.0)) * u2 * vpd) / (delta + gamma * (1.0 + 0.24 * u2))
    et_c3_d24 = (0.408 * delta * rng_mjh + gamma * (900.0 / 24.0 / (T + 273.0)) * u2 * vpd) / (delta + gamma * (1.0 + 0.34 * u2))
    print(f"  u2=1.5 m/s: C3_on_hr={et_c3_hr:.3f} vs ASCE={et_asce:.3f} ({100*(et_c3_hr/et_asce-1):+.1f}%) | C3/24={et_c3_d24:.3f} ({100*(et_c3_d24/et_asce-1):+.2f}%)")
    u2b = 2.6
    et_asce2 = (0.408 * delta * rng_mjh + gamma * (37.0 / (T + 273.0)) * u2b * vpd) / (delta + gamma * (1.0 + 0.24 * u2b))
    et_c3_d24_2 = (0.408 * delta * rng_mjh + gamma * (900.0 / 24.0 / (T + 273.0)) * u2b * vpd) / (delta + gamma * (1.0 + 0.34 * u2b))
    print(f"  u2=2.6 m/s: C3/24={et_c3_d24_2:.3f} vs ASCE={et_asce2:.3f} ({100*(et_c3_d24_2/et_asce2-1):+.2f}%)")
    print("DONE.")


if __name__ == "__main__":
    main()
