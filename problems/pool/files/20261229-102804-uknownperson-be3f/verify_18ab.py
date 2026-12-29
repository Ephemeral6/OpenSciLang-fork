"""Independent high-precision check of Energies 15(3):1152 Tables 4-6 and synthetic TRT examples."""

from decimal import Decimal, getcontext
import math

getcontext().prec = 30
PI = Decimal("3.141592653589793238462643383279502884197")


def main() -> None:
    print("=== 1. Seven-BHE Table 4/6 check (P = 4000 W, and q = 52.36 W/m for BHE 1-5) ===")
    # (bhe, H_m, q_table4, k_table6, lam_cm_table6, flow_dm3_min, dT_K)
    rows = [
        (1, "76.2", "52.36", "2.1745", "1.917", "20.00", "2.867"),
        (2, "76.2", "52.36", "2.377",  "1.753", "19.99", "2.907"),  # printed "2377"
        (3, "76.2", "52.36", "2.085",  "2.003", "20.00", "2.874"),
        (4, "76.2", "52.36", "1.488",  "2.802", "19.89", "2.876"),
        (5, "76.2", "52.36", "2.081",  "1.962", "20.00", "2.880"),
        (6, "100.0", "40.00", "1.216", "2.701", "20.00", "3.643"),
        (7, "100.0", "40.00", "1.276", "2.600", "20.00", "3.587"),
    ]
    print(f"{'BHE':>3} | {'lam(4kW)':>11} {'lam_cm':>7} {'diff%':>7} | {'lam(q4)':>11} {'diff_q%':>8} | {'P_req(W)':>9} {'q_req(W/m)':>11}")
    for bhe, h_s, q4_s, k_s, lcm_s, _, _ in rows:
        h = Decimal(h_s)
        q4 = Decimal(q4_s)
        k = Decimal(k_s)
        lcm = Decimal(lcm_s)
        p4k = Decimal("4000")
        lam_4k = p4k / (Decimal("4") * PI * h * k)
        diff_pct = (lcm - lam_4k) / lam_4k * Decimal("100")
        lam_q4 = q4 / (Decimal("4") * PI * k)
        diff_q = (lcm - lam_q4) / lam_q4 * Decimal("100")
        p_req = lcm * Decimal("4") * PI * h * k
        q_req = p_req / h
        print(
            f"{bhe:3d} | {lam_4k:11.9f} {lcm:7.3f} {diff_pct:+7.2f}% | "
            f"{lam_q4:11.6f} {diff_q:+8.2f}% | {p_req:9.2f} {q_req:11.8f}"
        )

    print("\nNote: q*H for BHE 1-5 = 52.36 * 76.2 =", Decimal("52.36") * Decimal("76.2"), "W")

    print("\n=== 2. Table 5 (hour 70) volumetric heat capacity and power check ===")
    rho_c_water = Decimal("4.17e6")  # J / (m^3 K)
    bhe1_dt = Decimal("2.867")
    for bhe, _, _, k_s, lcm_s, v_s, dt_s in rows:
        v_m3s = Decimal(v_s) * Decimal("1e-3") / Decimal("60")
        dt = Decimal(dt_s)
        rho_c_req = Decimal("4000") / (v_m3s * dt) / Decimal("1e6")  # MJ/(m^3 K)
        p_water = v_m3s * rho_c_water * dt
        h = Decimal("76.2") if bhe <= 5 else Decimal("100.0")
        lam_water = p_water / (Decimal("4") * PI * h * Decimal(k_s))
        print(
            f"BHE{bhe}: V={v_s:>5s} dm3/min, dT={dt_s} K -> "
            f"rho*c for 4kW = {rho_c_req:.3f} MJ/(m3 K); P(water 4.17) = {p_water:.2f} W, lam={lam_water:.3f}"
        )
    dt6_over_dt1 = Decimal("3.643") / bhe1_dt
    print(f"BHE6 dT / BHE1 dT = {dt6_over_dt1:.6f}")

    # Single-record dilution check: 70 equal-weight records, 1 at P_70h(BHE6) with water, 69 at mean P_rest -> avg = P_req(BHE6)
    p6_req = Decimal("2.701") * Decimal("4") * PI * Decimal("100.0") * Decimal("1.216")
    p6_70h = (Decimal("20.00") * Decimal("1e-3") / Decimal("60")) * rho_c_water * Decimal("3.643")
    p_rest_69 = (Decimal("70") * p6_req - p6_70h) / Decimal("69")
    print(f"BHE6 70-record avg check: 1 @ {p6_70h:.2f} W + 69 @ {p_rest_69:.2f} W -> avg = {p6_req:.2f} W")
    # Also using BHE1's implied rho*c = 4000 / (V1*dT1)
    rc_bhe1 = Decimal("4000") / ((Decimal("20.00") * Decimal("1e-3") / Decimal("60")) * bhe1_dt)
    p6_ratio = (Decimal("20.00") * Decimal("1e-3") / Decimal("60")) * rc_bhe1 * Decimal("3.643")
    p_rest_ratio = (Decimal("70") * p6_req - p6_ratio) / Decimal("69")
    print(f"BHE6 using BHE1 rho*c={rc_bhe1/Decimal('1e6'):.4f} MJ/(m3 K): P_70h={p6_ratio:.2f} W -> 69 rest avg={p_rest_ratio:.2f} W")

    print("\n=== 3. Synthetic controls cited in target ===")
    slope = Decimal("2") / Decimal("2").ln()
    print(f"2 / ln(2) = {slope:.6f}")
    # Multiply-then-average vs average-then-multiply: e.g. V=[1,3], dT=[2000,6000] (or any example yielding 14000 vs 12000)
    print(f"t_min = 20*r_b^2/alpha:")
    for rb, alpha, label in [
        ("0.05", "5e-4", "r_b=0.05 m, alpha=5e-4 m2/s"),
        ("0.01", "1e-6", "r_b=0.01 m, alpha=1e-6 m2/s"),
        ("0.02", "1e-6", "d=0.02 m mistaken as r_b, alpha=1e-6 m2/s"),
    ]:
        tmin = Decimal("20") * Decimal(rb) ** 2 / Decimal(alpha)
        print(f"  {label}: {tmin} s")


if __name__ == "__main__":
    main()
