"""Independent analytical checks for legacy-43d2af436dcb
(Seehaus, Gardner & Nilsson 2026, The Cryosphere 20, 6107-6130, doi:10.5194/tc-20-6107-2026).

Usage:
    python seehaus_verify.py > seehaus_output.txt
"""
import math


def matern52(r):
    s = math.sqrt(5.0) * r
    return (1.0 + s + (s * s) / 3.0) * math.exp(-s)


def main():
    print("=== 1. LOG(0.24) NOISE VARIANCE (p. 6111) ===")
    print(f"ln(0.24)    = {math.log(0.24):.4f} (< 0)")
    print(f"log10(0.24) = {math.log10(0.24):.4f} (< 0)")
    print(f"exp(ln(0.24))^2 = {0.24 ** 2:.4f}")

    print("\n=== 2. EQ. (1) DIMENSION, JUMP & JENSEN BOUNDS (p. 6113, d_cor = 10 km) ===")
    print(f"sqrt(1000) = {math.sqrt(1000.0):.4f}, sqrt(5) = {math.sqrt(5.0):.4f}")
    A_LB = 4.55 / 0.00061
    A_SV = 4.85 / 0.00162
    for label, A, var, sig_pub, dV_pub in [
        ("Larsen-B", A_LB, 0.20, 0.02, 0.17),
        ("Svalbard", A_SV, 0.18, 0.03, 0.10),
    ]:
        smax = math.sqrt(var)
        s_lit_km = math.sqrt(math.pi * 10.0 / (5.0 * A)) * smax
        s_lit_m = math.sqrt(math.pi * 10000.0 / (5.0 * A * 1e6)) * smax
        s_sq = math.sqrt(math.pi * 100.0 / (5.0 * A)) * smax
        print(f"{label} (A={A:.1f} km^2, E[var]={var}, sqrt(E[var])={smax:.4f}):")
        print(f"  literal pi*d_cor (km): max sigma={s_lit_km:.5f} m/a, max dV={s_lit_km*A/1000:.4f} km^3/a (pub: {sig_pub}/{dV_pub})")
        print(f"  literal pi*d_cor (m):  max sigma={s_lit_m:.6f} m/a, max dV={s_lit_m*A/1000:.5f} km^3/a")
        print(f"  pi*d_cor^2 (10 km):    max sigma={s_sq:.4f} m/a, max dV={s_sq*A/1000:.3f} km^3/a")

    print("\n=== 3. MATERN 5/2 GLACIER-ID CORRELATION (l_ID = 1, p. 6111) ===")
    print(f"|dID|=1: {matern52(1.0)*100:.2f}%")
    print(f"|dID|=2: {matern52(2.0)*100:.2f}%")

    print("\n=== 4. IMPLIED AREAS & HALF-ULP INTERVALS (pp. 6115, 6119) ===")
    lb_lo, lb_hi = 4.545 / 0.000615, 4.555 / 0.000605
    lb95_lo, lb95_hi = 0.945 * lb_lo, 0.955 * lb_hi
    tdx_lo, tdx_hi = 5.255 / 0.000725, 5.265 / 0.000715
    print(f"A_LB  = {A_LB:.1f} km^2, half-ULP = [{lb_lo:.1f}, {lb_hi:.1f}] km^2")
    print(f"95%   = [{lb95_lo:.1f}, {lb95_hi:.1f}] km^2 (assuming 94.5%-95.5%)")
    print(f"A_TDX = {5.26/0.00072:.1f} km^2, half-ULP = [{tdx_lo:.1f}, {tdx_hi:.1f}] km^2")
    print(f"Gap TDX_lo - 95%_hi = {tdx_lo - lb95_hi:.1f} km^2; LB_lo - TDX_hi = {lb_lo - tdx_hi:.1f} km^2")

    print("\n=== 5. VOLUME TO MASS CONVERSION (4.55 +/- 0.17 km^3/a at 850 +/- 60 kg/m^3) ===")
    m = 4.55 * 0.850
    dm_rho = 4.55 * 0.060
    dm_tot = math.sqrt((0.17 * 0.850) ** 2 + (4.55 * 0.060) ** 2)
    print(f"Mass loss = {m:.2f} +/- {dm_rho:.2f} Gt/a (density err only), +/- {dm_tot:.2f} Gt/a (with dV err)")


if __name__ == "__main__":
    main()