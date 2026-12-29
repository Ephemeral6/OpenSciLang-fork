"""Independent verification of legacy-d58170daa3b5 (Zhou et al. 2025, arXiv:2506.05094v1).

Single-threaded pure-stdlib script checking:
  1. Table 1 initial composition closure, dY/dZ back-solve, and initial vs surface [M/H]
  2. Stefan-Boltzmann luminosity audit for Tables 3 & 4 (with strict rounding intervals
     and a T_eff,sun consistency test)
  3. AI Phe Table 2 log g, regime candidates, age diff, Teff ratio, and Delta[Fe/H]
  4. KIC 10001167 / KIC 9970396 mass, log g, nu_max, and Delta nu scaling checks
  5. Exact rational bounds, u64 overflow safety for the draft Rattle predicates,
     matching-point pressure ratio, and positive/negative controls
"""
from fractions import Fraction as F
import math

Y0 = F(248, 1000)
K_HE = F(97, 100)
ZX_SUN = F(181, 10000)
GM_SUN = 1.3271244e26  # cm^3 s^-2 (IAU 2015 nominal GM_sun)
R_SUN = 6.957e10       # cm (IAU 2015 nominal R_sun, also Table 1)
TEFF_SUN = 5772.0      # K (IAU 2015 nominal Teff_sun, also Table 1)
SIGMA_SB = 5.670374419e-5  # erg cm^-2 s^-1 K^-4 (exact CODATA 2018)


def logg_cgs(m_sun, r_sun):
    return math.log10(GM_SUN * m_sun / (r_sun * R_SUN) ** 2)


def regime(lg):
    if lg < 1.5 or lg > 5.0:
        return "out_of_range"
    if lg >= 4.0:
        return "linear"
    if lg <= 3.5:
        return "cubic"
    return "blend"


def main():
    print("== 1. Table 1 initial composition closure & initial vs surface [M/H] ==")
    Xi, Yi, Zi = F(7232, 10000), F(2622, 10000), F(146, 10000)
    Xs, Ys, Zs = F(7490, 10000), F(2374, 10000), F(136, 10000)
    assert Xi + Yi + Zi == 1
    assert Xs + Ys + Zs == 1
    y_calc = Y0 + K_HE * Zi
    x_calc = 1 - y_calc - Zi
    dydz_back = (Yi - Y0) / Zi
    print(f"  Init sum={Xi+Yi+Zi}, Surf(1D-3D) sum={Xs+Ys+Zs}")
    print(f"  Y0 + 0.97*Z_init = {y_calc} ({float(y_calc):.6f}), X_closed = {x_calc} ({float(x_calc):.6f})")
    print(f"  Back-solved dY/dZ = {dydz_back} ({float(dydz_back):.6f}) vs paper 0.97")
    print(f"  Ref col Z_s/X_s = {float(F(134,10000)/F(7381,10000)):.6f} (printed 0.0181)")
    zx_i_tab = Zi / Xi
    zx_i_cls = Zi / x_calc
    zx_s_tab = Zs / Xs
    mh_i_tab = math.log10(float(zx_i_tab / ZX_SUN))
    mh_i_cls = math.log10(float(zx_i_cls / ZX_SUN))
    mh_s_tab = math.log10(float(zx_s_tab / ZX_SUN))
    print(f"  (Z/X)_init(tab)={float(zx_i_tab):.6f} [M/H]={mh_i_tab:+.6f}")
    print(f"  (Z/X)_surf(tab)={float(zx_s_tab):.6f} [M/H]={mh_s_tab:+.6f} (printed 0.01815)")
    print(f"  Delta [M/H] (tab init - surf)    = {mh_i_tab - mh_s_tab:.6f} dex")
    print(f"  Delta [M/H] (closed init - surf) = {mh_i_cls - mh_s_tab:.6f} dex")

    print("== 2. Stefan-Boltzmann luminosity audit (Tables 3 & 4) ==")
    l_sun_cgs = 4.0 * math.pi * R_SUN**2 * SIGMA_SB * TEFF_SUN**4
    print(f"  4*pi*R_sun^2*sigma*5772^4 = {l_sun_cgs:.5e} erg/s (IAU 2015 nominal: 3.828e33)")
    print(f"  10**1.2 = {10**1.2:.6f} (paper: approximately 15.8); 0.01% of 10000 K = {1e-4*10000:.1f} K")
    rows = [
        ("KIC 9970396 best", 8.052, 0.0005, 4793, 0.5, 30.83, 0.005),
        ("KIC 9970396 median", 8.023, 0.0005, 4852, 0.5, 31.89, 0.005),
        ("KIC 9970396 obs", 8.035, 0.074, 4825, 85.0, 30.53, 1.85),
        ("KIC 10001167 best", 13.03, 0.005, 4618, 0.5, 69.2, 0.05),
        ("KIC 10001167 median", 12.90, 0.005, 4603, 0.5, 66.5, 0.05),
        ("KIC 10001167 obs", 13.03, 0.21, 4625, 59.0, 71.7, 3.8),
    ]
    for name, r, dr, t, dt, lt, dlt in rows:
        lc = r**2 * (t / TEFF_SUN)**4
        l_lo = (r - dr)**2 * ((t - dt) / TEFF_SUN)**4
        l_hi = (r + dr)**2 * ((t + dt) / TEFF_SUN)**4
        overlap = not (l_hi < lt - dlt or l_lo > lt + dlt)
        print(f"  {name:20s}: calc={lc:6.3f} tab={lt:5.2f} diff={100*(lc/lt-1):+6.2f}% | [{l_lo:.3f},{l_hi:.3f}] vs [{lt-dlt:.3f},{lt+dlt:.3f}] overlap={overlap}")
    # Diagnostic: what Teff_sun reproduces each best model exactly?
    tsun_9970 = 4793 * (8.052**2 / 30.83)**0.25
    tsun_1000 = 4618 * (13.03**2 / 69.2)**0.25
    l_9970_at_tsun1000 = 8.052**2 * (4793 / tsun_1000)**4
    print(f"  [Diag] Implied Teff_sun for KIC9970 best={tsun_9970:.2f} K, KIC1000 best={tsun_1000:.2f} K")
    print(f"  [Diag] If Teff_sun={tsun_1000:.2f} K, KIC9970 best L={l_9970_at_tsun1000:.3f} vs tab 30.83 ({100*(l_9970_at_tsun1000/30.83-1):+.2f}%)")
    # Also check how much R or Teff change at Teff_sun=5772 K is needed for KIC1000 best L=69.2
    t_req_1000 = 5772 * (69.2 / 13.03**2)**0.25
    r_req_1000 = math.sqrt(69.2) / (4618 / 5772)**2
    print(f"  [Diag] At Teff_sun=5772 K, L=69.2 requires Teff={t_req_1000:.2f} K (at R=13.03) or R={r_req_1000:.4f} R_sun (at Teff=4618)")

    print("== 3. AI Phe Table 2 ==")
    for name, m, r, t in [("primary", 1.244, 2.934, 5047), ("secondary", 1.194, 1.803, 6177)]:
        lg = logg_cgs(m, r)
        print(f"  {name:9s}: log g={lg:.4f} regime={regime(lg)} L/L_sun={r**2*(t/TEFF_SUN)**4:.3f}")
    print(f"  age diff: /4.69 = {100*(4.73-4.69)/4.69:.4f}%, /4.73 = {100*(4.73-4.69)/4.73:.4f}%")
    print(f"  Teff ratio: model 5047/6177 = {5047/6177:.5f} (paper 0.817), obs 5094/6199 = {5094/6199:.5f} (paper 0.821+/-0.004)")
    print(f"  Delta[Fe/H]: model={(-0.10)-(-0.22):.2f}, obs={(-0.13)-(-0.17):.2f}")

    print("== 4. KIC 10001167 & KIC 9970396 mass/seismic checks ==")
    lg_obs = logg_cgs(0.934, 13.03)
    lg_mod = logg_cgs(0.998, 13.03)
    print(f"  KIC1000 log g: obs={lg_obs:.4f} ({regime(lg_obs)}), mod={lg_mod:.4f} ({regime(lg_mod)}), diff={lg_mod-lg_obs:+.4f} dex")
    print(f"  nu_max ratio: (M_m/M_o)*sqrt(T_o/T_m)={(0.998/0.934)*math.sqrt(4625/4618):.4f} vs table 20.4/19.9={20.4/19.9:.4f}")
    print(f"  Delta_nu ratio: sqrt(M_m/M_o)={math.sqrt(0.998/0.934):.4f} vs text 2.767/2.734={2.767/2.734:.4f}")
    print(f"  KIC9970 mass offset: (1.229-1.178)/0.015 = {(1.229-1.178)/0.015:.2f} sigma")

    print("== 5. Exact algebraic bounds & Rattle u64 overflow safety checks ==")
    z_max = (1 - Y0) / (1 + K_HE)
    assert z_max == F(376, 985)
    assert 381700 * 1 <= float(z_max) * 1e6 < 381800
    assert (10**7 * 316**2 <= 32761 * 100**2) and (10**7 * 317**2 > 32761 * 100**2)
    u64_max = (1 << 64) - 1
    assert 10**7 * (999999)**2 < u64_max
    assert 32761 * (999999)**2 < u64_max
    # Draft Rattle helium_closure(14600) check
    z_ppm = 14600
    y_ppm = 248000 + (97 * z_ppm) // 100
    x_ppm = 1000000 - y_ppm - z_ppm
    assert (x_ppm, y_ppm) == (723238, 262162)
    # Integer draft candidate(1267, 700000, 218)
    assert 10**7 * 1267 >= 181 * 700000 and 10**7 * 1267**2 <= 32761 * 700000**2
    assert regime(2.18) == "cubic" and regime(3.999) == "blend" and regime(4.00) == "linear"
    print(f"  Z_max = {z_max} ({float(z_max):.6f}); ppm max=381700 OK, 381800 exceeds")
    print(f"  3.16 pass / 3.17 reject verified; max u64 LHS={10**7 * 999999**2} < 2^64-1={u64_max}")
    print(f"  helium_closure(14600 ppm) -> X={x_ppm}, Y={y_ppm}; candidate(1267,700000,218) -> cubic")


if __name__ == "__main__":
    main()
