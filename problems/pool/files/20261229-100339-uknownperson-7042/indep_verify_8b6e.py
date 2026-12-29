"""Independent verification of pool/20261226-061210-gavinnull-8b6e (Jeong et al. 2025, Ocean Sci. 21, 2085-2099).

Pure Python standard library; single-threaded; no author code executed.
Verifies printed-value arithmetic, rounding intervals, budget sum, GIA %,
VLM_local center & uncertainty correlation, Taylor-diagram bounds, and QC counts.
"""
from fractions import Fraction
import math

def main():
    print("=== [1] Budget & VLM_local (Sec. 3.3, pp. 2094-2096) ===")
    stero, d_stero = 0.73, 0.34
    bary, d_bary = 1.85, 0.02
    gia, d_gia = -0.11, 0.00
    s_sum, d_sum = 2.57, 0.35
    obs, d_obs = 5.27, 0.46
    sat, d_sat = 2.76, 0.42  # Check in XML if printed!

    comp_sum = round(stero + bary + gia, 4)
    print(f"STERO + BARY + GIA = {comp_sum:.2f} (rounding band [{comp_sum-0.015:.3f}, {comp_sum+0.015:.3f}]) vs printed Sum={s_sum:.2f} ([{s_sum-0.005:.3f}, {s_sum+0.005:.3f}])")
    print(f"STERO + BARY = {stero+bary:.2f}")
    print(f"GIA / Sum = {gia/s_sum*100:.4f}% (paper prints 'approximately 0.04 %')")
    print(f"STERO / Sum = {stero/s_sum*100:.2f}%, BARY / Sum = {bary/s_sum*100:.2f}%")
    vlm = s_sum - obs
    print(f"VLM_local = Sum - OBS = {vlm:.2f} (band [{vlm-0.010:.3f}, {vlm+0.010:.3f}]) vs printed -2.67")
    quad = math.hypot(d_sum, d_obs)
    print(f"sqrt(0.35^2 + 0.46^2) = {quad:.4f} (rounds to {quad:.2f})")
    # Correlation rho needed to give sigma_diff = 0.60 (within [0.595, 0.605])
    for sd in (0.595, 0.600, 0.605):
        rho = (d_sum**2 + d_obs**2 - sd**2) / (2.0 * d_sum * d_obs)
        print(f"  sigma_diff={sd:.3f} => implied trend-estimate corr rho = {rho:+.4f}")
    print(f"OBS - Satellite = {obs - sat:.2f} vs Sect. 4 'approximately 2.67 mm yr-1'")
    print(f"sqrt(0.46^2 + 0.42^2) = {math.hypot(d_obs, d_sat):.4f}")

    print("\n=== [2] Taylor identity & rounding-band bounds (Sec. 3.2, p. 2093) ===")
    # Centered RMSE^2 = sigma_obs^2 + sigma_mod^2 - 2 * r * sigma_obs * sigma_mod
    def crmse(so, sm, r):
        return math.sqrt(so**2 + sm**2 - 2.0 * r * so * sm)
    print(f"Satellite (so=0.16, sm=0.10, r=0.71): cRMSE = {crmse(0.16, 0.10, 0.71):.4f} m (vs printed 0.04 m)")
    # Rounding bounds: sm in [0.095, 0.105], r in [0.705, 0.715], RMSE <= 0.045
    so_grid = [i * 1e-4 for i in range(1, 2000)]
    min_crmse_016 = min(crmse(so, sm, r) for so in [0.155, 0.16, 0.165] for sm in [0.095, 0.105] for r in [0.705, 0.715])
    feas_fixed_sm = [so for so in so_grid if min(crmse(so, sm, r) for sm in [0.095, 0.105] for r in [0.705, 0.715]) <= 0.045]
    print(f"Satellite rounding-band min cRMSE (so in [0.155,0.165], sm in [0.095,0.105]) = {min_crmse_016:.4f} m")
    print(f"Satellite feasible paired so count (with sm fixed in [0.095,0.105], r<=0.715, RMSE<=0.045) = {len(feas_fixed_sm)}")
    print(f"Min possible cRMSE for sm=0.095, r=0.715 (any so) = {0.095*math.sqrt(1-0.715**2):.4f} m")
    # Analytic bound with sm free: min_sm sqrt(so^2 + sm^2 - 2*r*so*sm) = so * sqrt(1 - r^2)
    print(f"Analytic max so (sm free, r<=0.715, RMSE<=0.045) = {0.045/math.sqrt(1-0.715**2):.4f} m")
    print(f"HYCOM (r=-0.08<=0, RMSE=0.10): requires paired so <= 0.105 m (printed 0.16 m)")
    print(f"HYCOM-S (r=-0.39<=0, RMSE=0.12): requires paired so <= 0.125 m (2018-2022 not printed in paper)")
    # Check 0.155 / 0.132 / 0.047 vs 0.125 threshold
    for label, s_val in [("daily", 0.155), ("monthly", 0.132), ("deseasonalized monthly", 0.047)]:
        print(f"  HYCOM-S if paired so={s_val:.3f} m -> cRMSE >= {s_val:.3f} vs 0.125 m: {'IMPOSSIBLE' if s_val > 0.125 else 'FEASIBLE'}")

    print("\n=== [3] Fig. 12a unit check ===")
    print(f"BARY 1.85 mm/yr * 18.8 yr = {1.85*18.8:.2f} mm = {1.85*18.8/10:.2f} cm (~4 axis units if labelled [mm] instead of [cm])")

    print("\n=== [4] QC counts (Sec. 3.1 & Table 3, pp. 2091-2093) ===")
    total_claimed = 1_011_584
    nans = 165_702
    rem_claimed = 886_128
    good = 793_034
    bad_flags = [1725, 2052, 33_383, 56_024]
    bad_sum = sum(bad_flags)
    print(f"1,011,584 - 165,702 = {total_claimed - nans:,} (claimed {rem_claimed:,})")
    print(f"bad flags sum = {bad_sum:,} (prose '93 184')")
    print(f"good + bad = {good + bad_sum:,} (prose {rem_claimed:,}, diff={good+bad_sum-rem_claimed:+d})")
    print(f"good + bad + NaN = {good + bad_sum + nans:,} = 7305 * 144 ({7305*144:,})")
    print(f"Range 1121 + 815 = {1121 + 815} vs Table 3 {1725}")

if __name__ == "__main__":
    main()
