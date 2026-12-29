#!/usr/bin/env python3
"""Independently verify Uchiyama et al. (2019, AMT 12, 6465-6488) Table 4
dropped-5-row moment bounds, tightness/reachability, alternative RMSE/SD
definitions, simple-union negative control, and infeasible-bias example.

Pure Python standard library (fractions + math).
Does NOT execute any author-supplied code.
"""

from fractions import Fraction as F
import math


def main() -> int:
    # Official Table 4 values (amt-12-6465-2019-t04.xlsx, 532 nm rows)
    n_m, b_m, r_m = 1889, F("0.0437"), F("0.0839")   # Sun and moon
    n_s, b_s, r_s = 1192, F("0.0432"), F("0.0866")   # Sun
    n_l, b_l, r_l = 702,  F("0.0466"), F("0.0838")   # Moon
    h = F("0.00005")  # half-ULP for 4 decimal places

    n_R = n_s + n_l - n_m
    print(f"n_s + n_l = {n_s + n_l}, n_m = {n_m}, n_R = {n_R}")
    assert n_R == 5

    # 1. Center moments under RMSE = sqrt(sum e^2 / N)
    S_R = n_s * b_s + n_l * b_l - n_m * b_m
    Q_R = n_s * r_s**2 + n_l * r_l**2 - n_m * r_m**2
    ss_R = Q_R - S_R**2 / n_R
    print("\n=== 1. Center moments (RMSE denominator = N) ===")
    print(f"S_R = {float(S_R):.8f}, Q_R = {float(Q_R):.8f}, SS_R = Q_R - S_R^2/5 = {float(ss_R):.8f} (>=0: {ss_R >= 0})")

    # 2. Rounding bounds
    Q_min = n_s * (r_s - h)**2 + n_l * (r_l - h)**2 - n_m * (r_m + h)**2
    Q_max = n_s * (r_s + h)**2 + n_l * (r_l + h)**2 - n_m * (r_m - h)**2
    e_star = math.sqrt(float(Q_min) / n_R)
    S_min = n_s * (b_s - h) + n_l * (b_l - h) - n_m * (b_m + h)
    S_max = n_s * (b_s + h) + n_l * (b_l + h) - n_m * (b_m - h)
    print("\n=== 2. Rounding bounds (RMSE denominator = N) ===")
    print(f"Q_min = {Q_min} = {float(Q_min):.10f}")
    print(f"Q_max = {Q_max} = {float(Q_max):.10f}")
    print(f"inf max|e| = sqrt(Q_min/5) = {e_star:.10f}")
    print(f"S_R in [{float(S_min):.6f}, {float(S_max):.6f}], mean in [{float(S_min)/5:.4f}, {float(S_max)/5:.4f}]")

    # 3. Infimum / tightness check: all 5 dropped rows equal to e_star
    S_star = n_R * F(f"{e_star:.12f}")
    b_m_implied = (n_s * b_s + n_l * b_l - S_star) / n_m
    ss_s_rem = n_s * ((r_s - h)**2 - b_s**2)
    ss_l_rem = n_l * ((r_l - h)**2 - b_l**2)
    # After dropping 5 points of size e* from Sun (or Moon), remaining SS:
    ss_s_drop = (n_s * (r_s - h)**2 - Q_min) - (n_s * b_s - S_star)**2 / (n_s - n_R)
    ss_l_drop = (n_l * (r_l - h)**2 - Q_min) - (n_l * b_l - S_star)**2 / (n_l - n_R)
    print("\n=== 3. Tightness / infimum check ===")
    print(f"5*e* = {float(S_star):.6f} in [{float(S_min):.5f}, {float(S_max):.5f}]: {S_min <= S_star <= S_max}")
    print(f"implied merged Bias (at Sun/Moon center Bias) = {float(b_m_implied):.6f} (rounds to 0.0437)")
    print(f"Sun remaining SS margin (if all 5 from Sun) = {float(ss_s_drop):.4f}")
    print(f"Moon remaining SS margin (if all 5 from Moon) = {float(ss_l_drop):.4f}")
    # Strictly interior construction
    r_s_i, r_l_i, r_m_i = F("0.08655001"), F("0.08375001"), F("0.08394999")
    Q_i = n_s * r_s_i**2 + n_l * r_l_i**2 - n_m * r_m_i**2
    print(f"interior feasible max|e| = {math.sqrt(float(Q_i)/5):.10f} (< 0.32867)")

    # 4. Alternative 1: RMSE denominator = N - 1
    Q_min_n1 = (n_s - 1) * (r_s - h)**2 + (n_l - 1) * (r_l - h)**2 - (n_m - 1) * (r_m + h)**2
    Q_c_n1 = (n_s - 1) * r_s**2 + (n_l - 1) * r_l**2 - (n_m - 1) * r_m**2
    print("\n=== 4. Alternative: RMSE denominator = N - 1 ===")
    print(f"center SS_R = {float(Q_c_n1 - S_R**2/5):.6f}")
    print(f"Q_min(N-1) = {float(Q_min_n1):.10f}, inf max|e| = {math.sqrt(float(Q_min_n1)/5):.7f}")

    # 5. Alternative 2: 'RMSE' column actually SD around Bias: Q = N*(SD^2 + Bias^2)
    Q_c_sd = n_s * (r_s**2 + b_s**2) + n_l * (r_l**2 + b_l**2) - n_m * (r_m**2 + b_m**2)
    Q_min_sd = (
        n_s * ((r_s - h)**2 + (b_s - h)**2)
        + n_l * ((r_l - h)**2 + (b_l - h)**2)
        - n_m * ((r_m + h)**2 + (b_m + h)**2)
    )
    print("\n=== 5. Alternative: 'RMSE' is SD around Bias ===")
    print(f"center sqrt(Q_R/5) = {math.sqrt(float(Q_c_sd)/5):.6f}")
    print(f"unconstrained Q_min = {float(Q_min_sd):.6f}, lower bound max|e| >= {math.sqrt(float(Q_min_sd)/5):.4f}")

    # 6. Negative control: simple union (N = 1894)
    n_u = n_s + n_l
    b_u = (n_s * b_s + n_l * b_l) / n_u
    r_u = math.sqrt(float((n_s * r_s**2 + n_l * r_l**2) / n_u))
    print("\n=== 6. Negative control: simple union (N=1894) ===")
    print(f"union Bias = {float(b_u):.5f} (table: {float(b_m):.4f}), union RMSE = {r_u:.5f} (table: {float(r_m):.4f})")

    # 7. Infeasible merged Bias example: b_m = 0.04368
    b_m_bad = F("0.04368")
    S_bad = n_s * b_s + n_l * b_l - n_m * b_m_bad
    ss_bad = Q_R - S_bad**2 / 5
    print("\n=== 7. Infeasible merged Bias check (b_m = 0.04368) ===")
    print(f"S_R = {float(S_bad):.8f}, S_R^2/5 = {float(S_bad**2/5):.8f}, margin Q_R - S_R^2/5 = {float(ss_bad):.11f} (<0 infeasible)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
