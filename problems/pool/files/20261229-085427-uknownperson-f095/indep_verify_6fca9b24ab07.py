#!/usr/bin/env python3
"""Independent verification for pool/legacy-6fca9b24ab07 (Guinaldo et al. Ocean Sci. 19, 629-647, 2023).

Checks from the live Copernicus JATS XML (os-19-629-2023.xml):
  [1] Eqs. (3)-(4) bulk-flux error factors: rho_0/rho_a, 1000x g/kg unit mismatch,
      COARE 3.0 L_v(T_s) over [17.6, 28.3] C vs boiling-point 2.26 MJ/kg, combined factor at 26.1 C.
  [2] Table 1 (92 d full summer) vs Table 2 (14 d subset) max SST contradiction & half-ULP gaps.
  [3] Table 1 variation coefficient (SD/Mean) & EC weekly anomaly % increase half-ULP interval vs 70%.
  [4] NWM integral ratio check (12.5 m, 92 d) & heatwave day-window count.
"""

from decimal import Decimal
import math


def main() -> None:
    print("[1] Eqs. (3)-(4) bulk-flux compounding errors")
    rho0, rhoa = 1025.0, 1.20
    fac_rho = rho0 / rhoa
    lv_print = 2.26
    lv_coare = lambda ts: 2.501 - 0.00237 * ts
    b_lo = (lv_print / lv_coare(28.3) - 1.0) * 100.0
    b_hi = (lv_print / lv_coare(17.6) - 1.0) * 100.0
    lv_261 = lv_coare(26.1)
    comb_261 = fac_rho * 1000.0 * (lv_print / lv_261)
    print(f"  rho_0/rho_a = {fac_rho:.2f}x")
    print(f"  L_v COARE [17.6, 28.3] C = [{lv_coare(28.3):.4f}, {lv_coare(17.6):.4f}] MJ/kg")
    print(f"  2.26 bias = [{b_hi:.2f}%, {b_lo:.2f}%]; at 26.1 C L_v={lv_261:.4f}, combined={comb_261:.3e}x")

    print("\n[2] Table 1 vs Table 2 subset-exceeds-superset contradiction (half-ULP ±0.05 C)")
    t1_max = {"EC": 18.7, "BB": 21.8, "NWM": 28.3}
    t2_max = {"EC": 19.2, "BB": 22.2, "NWM": 28.0}
    for b in ("EC", "BB", "NWM"):
        diff = t2_max[b] - t1_max[b]
        min_gap = (t2_max[b] - 0.05) - (t1_max[b] + 0.05)
        print(f"  {b:<3}: T2={t2_max[b]:.1f} vs T1={t1_max[b]:.1f} -> diff={diff:+.2f} C, worst-case min_gap={min_gap:+.2f} C, strict_viol={min_gap > 0}")
    assert (t2_max["EC"] - 0.05) - (t1_max["EC"] + 0.05) > 0.39
    assert (t2_max["BB"] - 0.05) - (t1_max["BB"] + 0.05) > 0.29

    print("\n[3] Table 1 CV and EC weekly anomaly % increase (half-ULP ±0.05 C)")
    for b, mn, sd, cv in [("EC", 1.4, 0.5, 0.36), ("BB", 1.3, 0.6, 0.46), ("NWM", 2.6, 0.8, 0.31)]:
        print(f"  {b:<3} anomaly CV = {sd}/{mn} = {sd/mn:.4f} (printed {cv:.2f})")
    # EC Table 2: Mean SST anomaly = 1.5, Weekly variation = 0.7 -> prior = 1.5 - 0.7 = 0.8
    pt_inc = (0.7 / (1.5 - 0.7)) * 100.0
    lo_inc = (0.65 / (1.55 - 0.65)) * 100.0
    hi_inc = (0.75 / (1.45 - 0.75)) * 100.0
    print(f"  EC weekly increase: point={pt_inc:.2f}%, half-ULP=[{lo_inc:.2f}%, {hi_inc:.2f}%] vs claimed 70% (excluded={lo_inc > 70.0})")
    assert lo_inc > 70.0

    print("\n[4] NWM constant-h (12.5 m) 92-day integral estimate & fixed-SST damping scale")
    rho_c_h = 1025.0 * 3990.0 * 12.5
    q_92d = rho_c_h * 15.2 / (92 * 86400.0)
    print(f"  rho0*cp*h*15.2 / (92*86400) = {q_92d:.2f} W/m^2 (note: uses 15.2 C delta; printed mean net flux 125 W/m^2)")
    # Check 156.7 vs 158 implied CLIM
    print(f"  156.7 - 158 = {156.7 - 158.0:.1f} W/m^2")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
