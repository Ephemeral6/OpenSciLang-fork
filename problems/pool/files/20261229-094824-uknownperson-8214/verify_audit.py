"""Standalone independent verification script for legacy-7e0c56b0e87b
(audit of Gutiérrez-Guerra, Pérez-Hernández, and Vélez-Belchí, 2024,
Ocean Sci. 20, 1291-1308; DOI 10.5194/os-20-1291-2024;
Supplement DOI 10.5194/os-20-1291-2024-supplement).

Uses only Python standard library so it runs anywhere with zero local paths.
The Fig. 7 raster slopes recorded below were independently extracted from
the raw 2067x951 RGB PDF image (Object 191, PDF p. 13 / p. 1303) using a
deterministic coarse-to-fine Hough line-support search plus trimmed
column-median OLS (positive-control RMSE 0.282-0.460 px across all 8 lines).
"""

import math


def alpha_atan2_deg(s_up: float, s_oc: float, kappa: float = 1.0) -> float:
    u, o = kappa * s_up, kappa * s_oc
    return math.degrees(math.atan2(o - u, 1.0 + u * o))


def alpha_atan1_deg(s_up: float, s_oc: float, kappa: float = 1.0) -> float:
    u, o = kappa * s_up, kappa * s_oc
    return math.degrees(math.atan((o - u) / (1.0 + u * o)))


def half_ulp_box(s_up: float, s_oc: float, h: float = 0.005) -> tuple[float, float]:
    return alpha_atan2_deg(s_up + h, s_oc - h), alpha_atan2_deg(s_up - h, s_oc + h)


def main() -> None:
    print("=== 1. alpha_UI unit dependence, ranking inversion & algebra ===")
    sec43 = {
        "CalUS": (-0.06, 0.14),
        "CanUS": (-0.15, 0.20),
        "HuUS": (-0.30, -0.06),
        "BeUS": (-0.23, 0.14),
    }
    fig4 = {
        "CalUS": (-0.08, 0.14),
        "CanUS": (-0.15, 0.20),
        "HuUS": (-0.30, -0.06),
        "BeUS": (-0.20, 0.14),
    }
    scales = [
        ("degC/yr (k=0.1)", 0.1),
        ("degC/dec (k=1.0)", 1.0),
        ("degF/dec (k=1.8)", 1.8),
        ("degC/40yr (k=4.0)", 4.0),
        ("degC/cent (k=10.0)", 10.0),
        ("mK/yr (k=100.0)", 100.0),
    ]
    for label, ds in [("Sect. 4.3", sec43), ("Fig. 4 unswapped", fig4)]:
        print(f"  [{label}]")
        for sname, k in scales:
            vals = {b: alpha_atan2_deg(u, o, k) for b, (u, o) in ds.items()}
            rank = " > ".join(sorted(vals, key=lambda b: vals[b], reverse=True))
            row = " ".join(f"{b}={vals[b]:6.2f}" for b in ("CalUS", "CanUS", "HuUS", "BeUS"))
            print(f"    {sname:19s}: {row} | {rank}")

    can_1 = alpha_atan2_deg(-0.15, 0.20, 1.0)
    can_01 = alpha_atan2_deg(-0.15, 0.20, 0.1)
    can_18 = alpha_atan2_deg(-0.15, 0.20, 1.8)
    print(f"  CanUS ratios: k=1/k=0.1 = {can_1/can_01:.2f}x; k=1.8 = {can_18:.2f} deg ({(can_18/can_1-1)*100:+.1f}%)")

    k_star = 1.0 / math.sqrt(0.30 * 0.06)
    print(f"  HuUS peak: k*={k_star:.3f} -> {alpha_atan2_deg(-0.30, -0.06, k_star):.2f} deg; k=100 -> {alpha_atan2_deg(-0.30, -0.06, 100.0):.2f} deg")

    dot_can10 = 1.0 + (-1.5) * 2.0
    print(f"  CanUS k=10: dot={dot_can10:.1f}; atan1={alpha_atan1_deg(-0.15, 0.20, 10.0):+.2f} deg vs atan2={alpha_atan2_deg(-0.15, 0.20, 10.0):+.2f} deg")

    a0 = alpha_atan2_deg(-0.15, 0.20, 1.0)
    a_shift = alpha_atan2_deg(-0.15 + 0.50, 0.20 + 0.50, 1.0)
    print(f"  Uniform +0.50 C/dec shift on CanUS: alpha_UI {a0:.2f} -> {a_shift:.2f} deg (Delta_s unchanged at 0.35)")

    true_rad = math.atan2(0.14 - 0.57, 1.0 + 0.57 * 0.14)
    rhs_deg = math.degrees(math.atan(math.tan(true_rad) * math.cos(math.pi)))
    print(f"  BeUS DW1 (beta=180 deg): true={math.degrees(true_rad):+.2f} deg vs displayed RHS={rhs_deg:+.2f} deg")

    print("\n=== 2. Fig. 4 OC1<->DW1 swap & multi-way half-ULP checks ===")
    f4_lit = {
        "CalUS": (-0.08, 0.22, 0.14, 12, 11, 10),
        "CanUS": (-0.15, 0.29, 0.20, 20, 20, 20),
        "HuUS": (-0.30, -0.04, -0.06, 14, 14, 14),
        "BeUS": (-0.20, 0.57, 0.14, 20, 21, 21),
    }
    for b, (up, oc_lit, dw_lit, f5, s44, s5) in f4_lit.items():
        al = alpha_atan2_deg(up, oc_lit)
        lo_l, hi_l = half_ulp_box(up, oc_lit)
        au = alpha_atan2_deg(up, dw_lit)
        lo_u, hi_u = half_ulp_box(up, dw_lit)
        dw_a = alpha_atan2_deg(oc_lit, dw_lit)
        print(f"  {b:5s}: lit={al:5.2f} [{lo_l:.2f},{hi_l:.2f}] | unsw={au:5.2f} [{lo_u:.2f},{hi_u:.2f}] | F5={f5} S4.4/S1={s44} S5={s5} | DW1={dw_a:+.2f}")

    c43_lo, c43_hi = half_ulp_box(-0.06, 0.14)
    b43_lo, b43_hi = half_ulp_box(-0.23, 0.14)
    hp_lo, hp_hi = half_ulp_box(-0.30, +0.06)
    hn_lo, hn_hi = half_ulp_box(-0.30, -0.06)
    print(f"  CalUS Sect.4.3 (-0.06,+0.14): [{c43_lo:.2f}, {c43_hi:.2f}] deg (mid={alpha_atan2_deg(-0.06,0.14):.2f}; excludes 10)")
    print(f"  BeUS  Sect.4.3 (-0.23,+0.14): [{b43_lo:.2f}, {b43_hi:.2f}] deg (mid={alpha_atan2_deg(-0.23,0.14):.2f})")
    print(f"  HuUS  OC1='+0.06': [{hp_lo:.2f}, {hp_hi:.2f}] deg (mid={alpha_atan2_deg(-0.30,0.06):.2f}) vs '-0.06': [{hn_lo:.2f}, {hn_hi:.2f}] deg")

    print("\n=== 3. Table 3 vs Fig. 7 raw raster (independent Hough + trimmed OLS) ===")
    fig7_meas = [
        ("CalUS", "ERA5", +0.240, 0.039, +0.237, 613, 0.292),
        ("CalUS", "NCEP", +0.370, 0.073, +0.366, 565, 0.318),
        ("CanUS", "ERA5", +0.040, 0.017, +0.041, 626, 0.282),
        ("CanUS", "NCEP", +0.170, 0.034, +0.170, 576, 0.328),
        ("HuUS",  "ERA5", +0.330, 0.038, +0.326, 602, 0.384),
        ("HuUS",  "NCEP", +0.540, 0.070, +0.541, 510, 0.460),
        ("BeUS",  "ERA5", +0.015, 0.051, +0.150, 457, 0.298),
        ("BeUS",  "NCEP", -0.020, 0.072, -0.019, 442, 0.287),
    ]
    for reg, ser, t3, sd, fm, ncol, rmse in fig7_meas:
        print(f"  {reg:5s} {ser:4s}: T3={t3:+.3f} (SD={sd:.3f}, SD/T3={sd/abs(t3)*100:5.1f}%) | Fig7={fm:+.3f} | diff={fm-t3:+.3f} | n={ncol} rmse={rmse:.3f}px")
    print(f"  BeUS ERA5 ratio Fig7/T3 = {0.150/0.015:.1f}x; BeUS/CanUS = {0.150/0.040:.2f}x; SD/0.150 = {0.051/0.150*100:.1f}%")
    print(f"  BeUS ERA5 41-yr rise @ 74.0 px/mbar: true={0.150*4.1*74.0:.1f} px vs T3={0.015*4.1*74.0:.1f} px")

    print("\n=== 4. Tables 1-2 vs Fig. S2-S3 ===")
    atl = [
        ("Las Palmas east", 0.71, 0.71, 0.80, 0.80, 0.71),
        ("Santa Cruz",      0.89, 0.90, 0.71, 0.90, 0.66),
        ("Gran Canaria",    0.84, 0.85, 0.76, 0.72, 0.54),
        ("Tenerife south",  0.83, 0.84, 0.77, 0.68, 0.53),
    ]
    n_diff = 0
    for nm, nt2, ns3, et2, es3, r_e in atl:
        if abs(nt2 - ns3) > 1e-9:
            n_diff += 1
        if abs(et2 - es3) > 1e-9:
            n_diff += 1
        print(f"  {nm:15s}: NOAA {nt2:.2f}->{ns3:.2f} ({ns3-nt2:+.2f}) | EN4 {et2:.2f}->{es3:.2f} ({es3-et2:+.2f}) | r^2/T2={r_e**2/et2:.3f}")
    print(f"  Atlantic slope mismatches: {n_diff}/8")
    print(f"  EN4 r<0.70 count: {sum(1 for x in [0.71,0.66,0.54,0.53] if x < 0.70)}/4 (75%) vs prose 'three out of five' (60%)")

    print("\n=== 5. Baseline probe & Delta_s scale-covariance ===")
    yrs = list(range(1982, 2022))
    sst = [17.30 + 0.020 * (y - 1982) for y in yrs]
    c_a, c_b = sum(sst[:30]) / 30.0, sum(sst[9:39]) / 30.0
    def slope10(xs, ys):
        mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
        return sum((x-mx)*(y-my) for x,y in zip(xs,ys)) / sum((x-mx)**2 for x in xs) * 10.0
    print(f"  Baseline shift (1991-2020 minus 1982-2011): +{c_b-c_a:.3f} C; OLS slopes abs={slope10(yrs,sst):.3f}, A={slope10(yrs,[t-c_a for t in sst]):.3f}, B={slope10(yrs,[t-c_b for t in sst]):.3f}")
    r_ds_1 = (0.14 - (-0.06)) / (-0.06 - (-0.30))
    r_ds_10 = ((0.14 - (-0.06)) * 10) / ((-0.06 - (-0.30)) * 10)
    r_al_1 = alpha_atan2_deg(-0.06, 0.14, 1.0) / alpha_atan2_deg(-0.30, -0.06, 1.0)
    r_al_10 = alpha_atan2_deg(-0.06, 0.14, 10.0) / alpha_atan2_deg(-0.30, -0.06, 10.0)
    print(f"  Delta_s CalUS/HuUS: k=1 {r_ds_1:.4f} == k=10 {r_ds_10:.4f}; alpha_UI: k=1 {r_al_1:.4f} -> k=10 {r_al_10:.4f}")


if __name__ == "__main__":
    main()
