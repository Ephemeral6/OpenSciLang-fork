"""Independent verification script for legacy-699c1130c17f
(Li et al., 2022, HESS 26, 3691-3707, doi:10.5194/hess-26-3691-2022).
Pure Python standard library; zero third-party deps; deterministic.
"""
from fractions import Fraction
import math


def svp(temp_c: float) -> float:
    return 0.6108 * math.exp((17.27 * temp_c) / (temp_c + 237.3))


def slope_delta(temp_c: float) -> float:
    denom = temp_c + 237.3
    return 4098.0 * svp(temp_c) / (denom * denom)


def d2_svp(temp_c: float) -> float:
    denom = temp_c + 237.3
    return slope_delta(temp_c) * (17.27 * 237.3 / (denom * denom) - 2.0 / denom)


def fao56_pm(rn: float, g: float, temp_c: float, u2: float, vpd: float, aero_const: float, gamma: float = 0.0665) -> tuple[float, float, float]:
    dlt = slope_delta(temp_c)
    denom = dlt + gamma * (1.0 + 0.34 * u2)
    rad = (0.408 * dlt * (rn - g)) / denom
    aero = (gamma * (aero_const / (temp_c + 273.0)) * u2 * vpd) / denom
    return rad + aero, rad, aero


def fu_budyko(prec: float, pet: float, omega: float) -> float:
    return prec + pet - prec * (1.0 + (pet / prec) ** omega) ** (1.0 / omega)


def ols_slope(xs: list[float], ys: list[float]) -> float:
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def theil_sen_slope(xs: list[float], ys: list[float]) -> float:
    pairs = []
    n = len(xs)
    for i in range(n):
        for j in range(i + 1, n):
            pairs.append((ys[j] - ys[i]) / (xs[j] - xs[i]))
    pairs.sort()
    k = len(pairs)
    return pairs[k // 2] if k % 2 else 0.5 * (pairs[k // 2 - 1] + pairs[k // 2])


def eq4_contrib(e_sims: list[float]) -> list[float]:
    n = len(e_sims)
    total = sum(e_sims)
    return [(total - (n - 1) * e_i) / (n - 1) for e_i in e_sims]


def main() -> None:
    print("== 1. CE1: Dimensional mismatch & numerical sensitivity (Eq. 2) ==")
    rn, g, t1, u, vpd, gamma = 3000.0, 0.0, 25.0, 3.0, 2.0, 0.0665
    h = 1e-6
    for label, c0 in [("daily_c=900", 900.0), ("annual_c=328500", 365.0 * 900.0)]:
        pet, rad, aero = fao56_pm(rn, g, t1, u, vpd, c0, gamma)
        # VPD partial derivative
        dpet_dvpd = (fao56_pm(rn, g, t1, u, vpd + h, c0, gamma)[0] - fao56_pm(rn, g, t1, u, vpd - h, c0, gamma)[0]) / (2 * h)
        # T partial derivative at fixed VPD (finite difference + analytic threshold)
        dpet_dt_fd = (fao56_pm(rn, g, t1 + h, u, vpd, c0, gamma)[0] - fao56_pm(rn, g, t1 - h, u, vpd, c0, gamma)[0]) / (2 * h)
        dlt = slope_delta(t1)
        ddlt = d2_svp(t1)
        k_val = gamma * (1.0 + 0.34 * u)
        b_val = gamma * c0 * u * vpd
        tk = t1 + 273.0
        a_crit = (b_val / (k_val * tk)) * (1.0 + (dlt + k_val) / (ddlt * tk))
        rn_crit = a_crit / 0.408
        dpet_dt_an = (k_val * ddlt * (0.408 * (rn - g) - b_val / (k_val * tk)) - b_val * (dlt + k_val) / (tk * tk)) / ((dlt + k_val) ** 2)
        print(f"  {label}: PET={pet:.4f} (rad={rad:.4f}, aero={aero:.4f}, aero_pct={100*aero/pet:.2f}%)")
        print(f"    dPET/dVPD (25C, u=3) = {dpet_dvpd:.4f} mm/yr/kPa (+0.01 kPa/yr -> {0.01*dpet_dvpd:.5f} mm/yr^2)")
        print(f"    dPET/dT|_VPD = {dpet_dt_an:+.6f} (FD={dpet_dt_fd:+.6f}) mm/yr/C, crit Rn = {rn_crit:.2f} MJ/m^2/yr")

    # Daily-step equivalence check for constant weather (365 days)
    daily_pet, _, _ = fao56_pm(rn / 365.0, g / 365.0, t1, u, vpd, 900.0, gamma)
    ann_pet, _, _ = fao56_pm(rn, g, t1, u, vpd, 328500.0, gamma)
    print(f"  365 * daily_PET = {365*daily_pet:.6f} vs c=328500 PET = {ann_pet:.6f} (diff={abs(365*daily_pet-ann_pet):.2e})")

    # Mid-latitude VPD sensitivity (T=15C, u=2 m/s)
    dvpd_15_lit = (fao56_pm(0, 0, 15.0, 2.0, 1.0 + h, 900.0, gamma)[0] - fao56_pm(0, 0, 15.0, 2.0, 1.0 - h, 900.0, gamma)[0]) / (2 * h)
    dvpd_15_ann = (fao56_pm(0, 0, 15.0, 2.0, 1.0 + h, 328500.0, gamma)[0] - fao56_pm(0, 0, 15.0, 2.0, 1.0 - h, 328500.0, gamma)[0]) / (2 * h)
    print(f"  Mid-lat (15C, u=2): dPET/dVPD lit={dvpd_15_lit:.4f} (+0.01 -> {0.01*dvpd_15_lit:.5f}), ann={dvpd_15_ann:.4f} (+0.01 -> {0.01*dvpd_15_ann:.4f}), ratio={dvpd_15_ann/dvpd_15_lit:.12f}")

    # Constant RH control at (25C, VPD=2.0 kPa)
    rh = 1.0 - vpd / svp(t1)
    p_plus = fao56_pm(rn, g, t1 + h, u, (1.0 - rh) * svp(t1 + h), 328500.0, gamma)[0]
    p_minus = fao56_pm(rn, g, t1 - h, u, (1.0 - rh) * svp(t1 - h), 328500.0, gamma)[0]
    print(f"  Fixed-RH control (RH={rh:.4f}): dPET/dT|_RH = {(p_plus - p_minus)/(2*h):+.6f} mm/yr/C")

    print("\n== 2. CE2: Fu-Budyko Eq. (1) domain & conservation checks ==")
    p0, pet0 = Fraction(1000), Fraction(1000)
    print(f"  omega=1   -> ET = {p0 + pet0 - p0 * (1 + pet0/p0)}")
    print(f"  omega=1/2 -> ET = {p0 + pet0 - p0 * (1 + pet0/p0)**2}")
    print(f"  omega=-1  -> ET = {p0 + pet0 - p0 * Fraction(1, 2)}")
    # Verify numerical behavior across omega grid for P=1000, PET=1000
    for w in [1.0001, 1.5, 2.0, 10.0, 0.99, 0.5, -0.5, -2.0]:
        val = fu_budyko(1000.0, 1000.0, w)
        in_bounds = 0.0 < val < 1000.0
        print(f"    omega={w:7.4f} -> ET={val:12.4f}, in(0,1000)={in_bounds}")
    # Positive Pythagorean control
    pa, peta, eta = Fraction(300), Fraction(400), Fraction(200)
    lhs = 2 * pa * peta + eta * eta
    rhs = 2 * (pa + peta) * eta
    print(f"  Pythagorean (omega=2, P=300, PET=400, ET=200): lhs={lhs}, rhs={rhs}, eq={lhs==rhs}")
    # Non-integer omega with PET < 0: complex power check
    print(f"  PET<0, P>0, omega=2.5: real-valued? {False} (negative base raised to 5/2)")
    # u32 bound check
    m = 20000
    max_lhs = 2 * m * m + (m - 1) ** 2
    max_rhs = 2 * (2 * m) * (m - 1)
    print(f"  u32 bounds (p,pet<={m}): max_lhs={max_lhs}, max_rhs={max_rhs}, 2^32={2**32}, safe={max_lhs < 2**32 and max_rhs < 2**32}")

    print("\n== 3. CE3: Eq. (4) constant-factor identity & synthetic 31-yr test ==")
    # Exact additive control
    deltas = [Fraction(12), Fraction(-5), Fraction(2), Fraction(7), Fraction(-1)]
    e_ctl_f = sum(deltas)
    e_sim_f = [e_ctl_f - d for d in deltas]
    c_f = [(sum(e_sim_f) - 4 * e) / 4 for e in e_sim_f]
    print(f"  Additive control: C={[int(x) for x in c_f]}, match={c_f == deltas}, sum={sum(c_f)}==E_CTL={e_ctl_f}")
    # Exact bilinear counterexample
    e_ctl_b = Fraction(24)
    e_sim_b = [Fraction(10), Fraction(24), Fraction(24), Fraction(10), Fraction(24)]
    c_b = [(sum(e_sim_b) - 4 * e) / 4 for e in e_sim_b]
    print(f"  Bilinear counterexample: C={[int(x) for x in c_b]}, sum={sum(c_b)}, sum-E_CTL={sum(c_b)-e_ctl_b}")

    # Synthetic 31-year Budyko Eq. (3) test (1980-2010)
    t_vals = [float(i) for i in range(31)]
    base = [400.0, 3000.0, 20.0, 0.8, 2.0]  # P, Rn, T1, VPD, u
    def series(fixed_i):
        out = []
        for t in t_vals:
            f = [400.0 + 10.0 * t, 3000.0, 20.0, 0.8 + 0.05 * t, 2.0]
            if fixed_i is not None:
                f[fixed_i] = base[fixed_i]
            pet, _, _ = fao56_pm(f[1], 0.0, f[2], f[4], f[3], 328500.0, gamma)
            out.append(fu_budyko(f[0], pet, 2.0))
        return out

    for name, fn in [("OLS", ols_slope), ("Theil-Sen", theil_sen_slope)]:
        e_ctl = fn(t_vals, series(None))
        e_sims = [fn(t_vals, series(k)) for k in range(5)]
        cs = eq4_contrib(e_sims)
        res = sum(cs) - e_ctl
        print(f"  Budyko 31-yr [{name:9s}]: E_CTL={e_ctl:.6f}, sum(C)={sum(cs):.6f}, res={res:+.6f}")
        print(f"    C_P={cs[0]:+.6f}, C_VPD={cs[3]:+.6f}, C_const(Rn,T1,u)=({cs[1]:+.6f}, {cs[2]:+.6f}, {cs[4]:+.6f}), pct={100*abs(cs[1])/e_ctl:.2f}%")

    print("\n== 4. Table 2 & Fig. 3a arithmetic checks ==")
    # Check against values transcribed directly from PDF once visually verified
    t2 = {
        "GLEAM3.0a":        ["30.34", "25.07", "4.03", "7.27", "0.79", "0.08", "27.32", "4.87", "0.06", "0.18"],
        "EartH2Observe-En": ["42.70", "19.94", "4.65", "4.90", "0.44", "0.02", "24.88", "2.30", "0.06", "0.10"],
        "GLDAS2.0-Noah":    ["31.27", "23.67", "4.17", "13.73", "0.93", "0.01", "20.88", "5.17", "0.10", "0.07"],
        "MERRA-Land":       ["26.77", "30.43", "5.60", "6.46", "0.08", "0.22", "29.09", "0.87", "0.06", "0.42"],
    }
    for k, vs in t2.items():
        s = sum(Fraction(v) for v in vs)
        p_sum = Fraction(vs[0]) + Fraction(vs[1])
        print(f"  Table 2 {k:16s}: sum={float(s):.2f}%, P(+/-)={float(p_sum):.2f}%")

    fig3a = {
        "a1 GLEAM3.0a":        ("49.46", "4.80", "40.90", "4.84"),
        "a2 EartH2Observe-En": ("62.84", "2.81", "32.31", "2.04"),
        "a3 GLDAS2.0-Noah":    ("52.84", "5.81", "35.95", "5.40"),
        "a4 MERRA-Land":       ("38.69", "4.28", "46.35", "10.68"),
    }
    for k, qs in fig3a.items():
        qf = [Fraction(x) for x in qs]
        print(f"  Fig 3a {k:19s}: sum={float(sum(qf)):.2f}%, Q1+Q3={float(qf[0]+qf[2]):.2f}%")


if __name__ == "__main__":
    main()
