"""Independent verification of Tsesmelis et al. (2024) Atmosphere 15(12), 1465
GAIA Eq. (7), Table 2 t-statistics, Table 3 first-order Sobol indices, and
negative-ETo domain bounds (standard library only)."""

import math
import random
import time

# Table 2: (name, estimate, std_err, t_printed)
TABLE2 = [
    ("Constant", 1.3239, 0.0675631, 19.5951),
    ("Tmean", 0.0756187, 0.00116446, 64.9386),
    ("RH", -0.0524219, 0.000553502, -94.7094),
    ("Ra", 0.112095, 0.00139302, 80.4686),
]

B0 = 1.3239
BT = 0.0756187
BRH = -0.0524219
BRA = 0.112095

T_LO, T_HI = 1.63, 46.97
RH_LO, RH_HI = 0.0, 100.0
LAT_LO, LAT_HI = 33.0, 41.0


def ra_fao56(lat_deg, doy):
    """Extraterrestrial radiation Ra [MJ m^-2 d^-1], FAO-56 Eqs. (21)-(25), 365-day year."""
    phi = math.radians(lat_deg)
    arg = 2.0 * math.pi * doy / 365.0
    dr = 1.0 + 0.033 * math.cos(arg)
    delta = 0.409 * math.sin(arg - 1.39)
    x = max(-1.0, min(1.0, -math.tan(phi) * math.tan(delta)))
    omega_s = math.acos(x)
    g_sc = 0.0820  # MJ m^-2 min^-1
    return (24.0 * 60.0 / math.pi) * g_sc * dr * (
        omega_s * math.sin(phi) * math.sin(delta)
        + math.cos(phi) * math.cos(delta) * math.sin(omega_s)
    )


def gaia_eto(t_c, rh_pct, ra_mj):
    return B0 + BT * t_c + BRH * rh_pct + BRA * ra_mj


def main():
    t0 = time.perf_counter()

    print("== 1. Table 2 t-statistics check ==")
    for name, est, se, t_pr in TABLE2:
        t_calc = est / se
        diff = t_calc - t_pr
        assert abs(diff) < 0.005, (name, t_calc, t_pr)
        print(f"{name:8s}: est/se={t_calc:+.4f}, printed={t_pr:+.4f}, diff={diff:+.5f}")

    print("\n== 2. Positive control: FAO-56 Example 8 (20 S, DOY 246) ==")
    ra_ex8 = ra_fao56(-20.0, 246)
    print(f"Ra(-20 deg, DOY 246) = {ra_ex8:.4f} MJ m^-2 d^-1 (FAO-56 reports 32.2)")
    assert round(ra_ex8, 1) == 32.2

    print("\n== 3. Analytic first-order Sobol indices (independent linear model) ==")
    # Fine grid over lat 33..41 (step 0.1) x DOY 1..365
    grid = [(lat_i / 10.0, doy, ra_fao56(lat_i / 10.0, doy))
            for lat_i in range(330, 411) for doy in range(1, 366)]
    ra_vals = [g[2] for g in grid]
    ra_min_item = min(grid, key=lambda g: g[2])
    ra_max_item = max(grid, key=lambda g: g[2])
    ra_mean = sum(ra_vals) / len(ra_vals)
    var_ra_grid = sum((r - ra_mean) ** 2 for r in ra_vals) / len(ra_vals)
    var_ra_unif = (ra_max_item[2] - ra_min_item[2]) ** 2 / 12.0

    var_t = (T_HI - T_LO) ** 2 / 12.0
    var_rh = (RH_HI - RH_LO) ** 2 / 12.0

    print(f"Ra grid min={ra_min_item[2]:.4f} (lat={ra_min_item[0]}, DOY={ra_min_item[1]}), "
          f"max={ra_max_item[2]:.4f} (lat={ra_max_item[0]}, DOY={ra_max_item[1]})")
    for label, vra in [
        ("Ra uniform on [min, max]", var_ra_unif),
        ("Ra from lat 33-41 x DOY 1-365", var_ra_grid),
    ]:
        ct, crh, cra = BT**2 * var_t, BRH**2 * var_rh, BRA**2 * vra
        tot = ct + crh + cra
        print(f"{label}: S1 = (T={ct/tot:.4f}, RH={crh/tot:.4f}, Ra={cra/tot:.4f}), sum={((ct+crh+cra)/tot):.4f}")

    ratio_stated = (BT**2 * var_t) / (BRH**2 * var_rh)
    ratio_table3 = 0.147 / 0.715
    sd_t_stated = math.sqrt(var_t)
    sd_t_needed = math.sqrt(ratio_table3 * BRH**2 * var_rh) / BT
    unif_width_needed = sd_t_needed * math.sqrt(12.0)
    print(f"S_T/S_RH: stated uniform={ratio_stated:.4f}, Table 3={ratio_table3:.4f}")
    print(f"With RH~U(0,100): stated sd(T)={sd_t_stated:.2f} C (width {T_HI-T_LO:.2f} C), "
          f"needed sd(T)={sd_t_needed:.2f} C (uniform width {unif_width_needed:.2f} C)")
    print(f"Table 3 S1 sum = {0.147 + 0.715 + 0.138:.3f}")

    print("\n== 4. Independent Saltelli (2010) pick-freeze Monte Carlo check ==")
    rng = random.Random(20261229)
    n_mc = 60_000
    f_a = []
    f_b = []
    s_num = [0.0, 0.0, 0.0]
    for _ in range(n_mc):
        a = (rng.uniform(T_LO, T_HI), rng.uniform(RH_LO, RH_HI),
             ra_fao56(rng.uniform(LAT_LO, LAT_HI), rng.uniform(1.0, 365.0)))
        b = (rng.uniform(T_LO, T_HI), rng.uniform(RH_LO, RH_HI),
             ra_fao56(rng.uniform(LAT_LO, LAT_HI), rng.uniform(1.0, 365.0)))
        ya = gaia_eto(*a)
        yb = gaia_eto(*b)
        f_a.append(ya)
        f_b.append(yb)
        s_num[0] += yb * (gaia_eto(b[0], a[1], a[2]) - ya)
        s_num[1] += yb * (gaia_eto(a[0], b[1], a[2]) - ya)
        s_num[2] += yb * (gaia_eto(a[0], a[1], b[2]) - ya)
    all_y = f_a + f_b
    mu = sum(all_y) / len(all_y)
    var_y = sum((y - mu) ** 2 for y in all_y) / len(all_y)
    s1_mc = [val / (n_mc * var_y) for val in s_num]
    print(f"Saltelli MC (n={n_mc}, seed=20261229): S1 = (T={s1_mc[0]:.4f}, RH={s1_mc[1]:.4f}, Ra={s1_mc[2]:.4f})")

    print("\n== 5. Negative-ETo domain check ==")
    eto_min = gaia_eto(T_LO, RH_HI, ra_min_item[2])
    print(f"Full box minimum ETo at (T={T_LO}, RH={RH_HI}, Ra={ra_min_item[2]:.4f}) = {eto_min:.4f} mm/d")
    assert eto_min < 0.0

    # Apr-Sep (DOY 91..273 in non-leap year)
    gs_item = min((g for g in grid if 91 <= g[1] <= 273), key=lambda g: g[2])
    rh_zero = (B0 + BT * 10.0 + BRA * gs_item[2]) / (-BRH)
    print(f"Apr-Sep min Ra={gs_item[2]:.4f} (lat={gs_item[0]}, DOY={gs_item[1]}), "
          f"ETo=0 threshold at T=10 C: RH={rh_zero:.4f}%")
    assert gaia_eto(10.0, rh_zero + 0.01, gs_item[2]) < 0.0 < gaia_eto(10.0, rh_zero - 0.01, gs_item[2])

    # Negative control: non-zero interaction gives sum(S1) < 1
    rng2 = random.Random(42)
    xa = [(rng2.uniform(-1, 1), rng2.uniform(-1, 1)) for _ in range(20_000)]
    xb = [(rng2.uniform(-1, 1), rng2.uniform(-1, 1)) for _ in range(20_000)]
    fa = [x[0] * x[1] for x in xa]
    fb = [x[0] * x[1] for x in xb]
    m2 = sum(fa + fb) / (2 * len(xa))
    v2 = sum((y - m2) ** 2 for y in fa + fb) / (2 * len(xa))
    s1_int = [
        sum(fb[k] * (xb[k][0] * xa[k][1] - fa[k]) for k in range(len(xa))) / (len(xa) * v2),
        sum(fb[k] * (xa[k][0] * xb[k][1] - fa[k]) for k in range(len(xa))) / (len(xa) * v2),
    ]
    print(f"negative control (pure product x1*x2): S1=({s1_int[0]:.3f}, {s1_int[1]:.3f}), sum={sum(s1_int):.3f} < 1: True")
    assert sum(s1_int) < 0.2

    print(f"elapsed={time.perf_counter() - t0:.2f}s")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
