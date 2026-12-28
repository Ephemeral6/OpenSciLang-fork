#!/usr/bin/env python3
"""Independent verification of OpenSciLang record 20261228-114058-gavinnull-255b
(wide-a0-scale).

Does NOT read or run the original author's Python script.
Uses independent numerical methods (hyperbolic substitution x = cosh(t) for
Banik Eq. 8 quadrature) and an independent random seed (271828182).
"""
import math
import sys
import numpy as np

GM_SUN = 1.32712440018e20  # m^3 s^-2
AU_M = 1.495978707e11      # m
A0 = 1.2e-10               # m s^-2


def r_m_au(M, a0=A0):
    return math.sqrt(GM_SUN * M / a0) / AU_M


def g_n(M, s_au):
    r = s_au * AU_M
    return GM_SUN * M / (r * r)


def eq_mass_for_s_and_srm(s_kau, q, a0=A0):
    # s / r_M = q => r_M = s / q => M = a0 * (s / q)^2 / GM_sun
    r = (s_kau * 1000.0 / q) * AU_M
    return a0 * r * r / GM_SUN


def eq_mass_for_s_and_g(s_kau, g, factor=1.0):
    # factor = r / s (1.0 for projected, 1.2 for Chae Eq. 23)
    r = factor * s_kau * 1000.0 * AU_M
    return g * r * r / GM_SUN


def main():
    print("=== INDEPENDENT VERIFICATION: 20261228-114058-gavinnull-255b ===")
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}, Seed: 271828182")

    # Step 1: r_M
    print("\n[Step 1: r_M = sqrt(GM/a0)]")
    for M in (1.0, 1.5, 2.0):
        gm = GM_SUN * M
        rm_m = math.sqrt(gm / A0)
        rm_au = rm_m / AU_M
        print(f"  M={M:.1f}: GM={gm:.5e}, r_M={rm_m:.5e} m = {rm_au:.2f} au ({rm_au/1000:.4f} kau)")
    for a0_alt in (1.0e-10, 1.25e-10):
        print(f"  M=1.0, a0={a0_alt:.2e}: r_M={r_m_au(1.0, a0_alt):.2f} au")

    # Step 2: g_N(s) at s=2, 30 kau
    print("\n[Step 2: g_N(s) at s=2 and 30 kau]")
    for M in (1.0, 1.5, 2.0):
        for s_kau in (2.0, 30.0):
            gn = g_n(M, s_kau * 1000.0)
            print(f"  M={M:.1f}, s={s_kau:4.1f} kau: g_N={gn:.4e} m/s^2, g_N/a0={gn/A0:.5f}, s/r_M={s_kau*1000/r_m_au(M):.4f}")

    # Step 3: Check every pairwise equivalence mass, range, and ratio claimed in 255b
    print("\n[Step 3: Pairwise equivalence masses, ranges, and ratios]")
    print(f"  Chae s/rM=0.15 vs s=1 kau:     M = {eq_mass_for_s_and_srm(1.0, 0.15):.3f} M_sun  (ref: 0.90)")
    print(f"  Chae s/rM=0.7  vs s=5 kau:     M = {eq_mass_for_s_and_srm(5.0, 0.7):.3f} M_sun  (ref: 1.03)")
    print(f"  Chae gN=1e-10 vs 5 kau (r=s):  M = {eq_mass_for_s_and_g(5.0, 1e-10, 1.0):.3f} M_sun  (ref: 0.42)")
    print(f"  Chae gN=1e-10 vs 5 kau (1.2s): M = {eq_mass_for_s_and_g(5.0, 1e-10, 1.2):.3f} M_sun  (ref: 0.61)")
    print(f"  Chae gN=1e-9  vs 2 kau (r=s):  M = {eq_mass_for_s_and_g(2.0, 1e-9, 1.0):.3f} M_sun  (ref: 0.67)")
    print(f"  Chae gN=1e-9  vs 2 kau (1.2s): M = {eq_mass_for_s_and_g(2.0, 1e-9, 1.2):.3f} M_sun  (ref: 0.97)")
    print(f"  Yoon gN=1e-11 vs 50 kau (r=s): M = {eq_mass_for_s_and_g(50.0, 1e-11, 1.0):.3f} M_sun  (ref: 4.22)")
    print(f"  Pitt gN=30a0  vs 1.25 kAU:     M = {eq_mass_for_s_and_g(1.25, 30*A0, 1.0):.3f} M_sun  (ref: 0.95)")
    print(f"  Pitt gN=0.2a0 vs 20 kAU:       M = {eq_mass_for_s_and_g(20.0, 0.2*A0, 1.0):.3f} M_sun  (ref: 1.62)")
    print(f"  Pitt gN=a0 vs 7.07 kAU (r=s):  M = {eq_mass_for_s_and_g(7.07, A0, 1.0):.3f} M_sun  (ref: 1.01)")
    print(f"  Pitt gN=a0 vs 7.07 kAU (1.2s): M = {eq_mass_for_s_and_g(7.07, A0, 1.2):.3f} M_sun  (ref: 1.46)")

    print("\n  Ranges & conversions:")
    print(f"  Banik 2-30 kAU, M=0.464-4.31: min s/rM = {2000/r_m_au(4.31):.4f} (ref 0.137), max s/rM = {30000/r_m_au(0.464):.3f} (ref 6.27)")
    print(f"  Banik gN/a0 range: {g_n(4.31, 2000)/A0:.2f} to {g_n(0.464, 30000)/A0:.4f} (ref 53.2 to 0.025)")
    print(f"  Banik r_sky/r_M=0.2-1 at M=1.5: {0.2*r_m_au(1.5)/1000:.2f}-{1.0*r_m_au(1.5)/1000:.2f} kau (ref 1.72-8.61)")
    print(f"  Chae s/rM=0.7: gN(s)/a0={0.7**-2:.3f} (ref 2.04), gN(1.2s)/a0={(1.2*0.7)**-2:.3f} ({A0*(1.2*0.7)**-2:.3e} m/s^2, ref 1.42 a0, 1.70e-10)")
    print(f"  Chae log10(1.70e-10 / 1e-10) = {math.log10(A0*(1.2*0.7)**-2 / 1e-10):.3f} dex (ref 0.23 dex)")
    print(f"  Chae s/rM=1.6 at M=1.0: s={1.6*r_m_au(1.0)/1000:.2f} kau (ref 11.25)")
    print(f"  Yoon gN=1e-10/1e-10.3/1e-11 at M=1.0 (3D r): {[round(math.sqrt(GM_SUN/(10**lg))/AU_M/1000, 2) for lg in (-10,-10.3,-11)]} (ref 7.70, 10.88, 24.35)")
    print(f"  Yoon same at r=1.2s (s): {[round(math.sqrt(GM_SUN/(10**lg))/AU_M/1000/1.2, 2) for lg in (-10,-10.3,-11)]} (ref 6.42, 9.06, 20.29)")
    print(f"  Pitt 7.07 kAU at M=1.5: gN(s)/a0={g_n(1.5,7070)/A0:.3f} (ref 1.48), gN(1.2s)/a0={g_n(1.5,1.2*7070)/A0:.3f} (ref 1.03); M=1.0 gN(s)/a0={g_n(1.0,7070)/A0:.3f} (ref 0.99)")

    print("\n  M=1.5 comparison table ratios:")
    g_07_12 = (1.2 * 0.7) ** -2
    g_5_12 = g_n(1.5, 1.2 * 5000) / A0
    g_1e10 = 1e-10 / A0
    g_5_s = g_n(1.5, 5000) / A0
    s_1e10_12 = math.sqrt(GM_SUN * 1.5 / 1e-10) / AU_M / 1000 / 1.2
    s_1e10_s = math.sqrt(GM_SUN * 1.5 / 1e-10) / AU_M / 1000
    s_07 = 0.7 * r_m_au(1.5) / 1000
    print(f"  s/rM=0.7 (s={s_07:.2f}) vs gN=1e-10 (r=1.2s, s={s_1e10_12:.2f}): accel ratio={g_07_12/g_1e10:.3f} (ref 1.70), sep ratio={s_1e10_12/s_07:.3f} (ref 1.30)")
    print(f"  5 kau vs gN=1e-10 (r=1.2s): accel ratio={g_5_12/g_1e10:.3f} (ref 2.47), sep ratio={s_1e10_12/5.0:.3f} (ref 1.57)")
    print(f"  5 kau vs gN=1e-10 (r=s, s={s_1e10_s:.2f}): accel ratio={g_5_s/g_1e10:.3f} (ref 3.56), sep ratio={s_1e10_s/5.0:.3f} (ref 1.89)")

    # Step 4: Exact smooth quadrature of Banik Eq. (8): P(x) \propto x^{-2.6} / sqrt(x^2 - 1), x >= 1
    # Substitution x = cosh(t), dx = sinh(t) dt, sqrt(x^2 - 1) = sinh(t) -> EXACT singularity cancellation!
    # So P(t) dt \propto (cosh(t))^{-2.6} dt on t in [0, infinity)!
    print("\n[Step 4: Banik Eq. (8) projection posterior via nonsingular x=cosh(t) quadrature]")
    t = np.linspace(0.0, 12.0, 240001)
    w = np.cosh(t) ** (-2.6)
    # Cumulative trapezoidal rule
    dt = t[1] - t[0]
    cdf = np.zeros_like(t)
    cdf[1:] = np.cumsum(0.5 * (w[:-1] + w[1:]) * dt)
    cdf /= cdf[-1]
    x_grid = np.cosh(t)

    def quantile(p):
        return float(np.interp(p, cdf, x_grid))

    def tail_gt(x0):
        t0 = math.acosh(x0)
        return float(1.0 - np.interp(t0, t, cdf))

    x_med = quantile(0.5)
    print(f"  x quantiles: 16%={quantile(0.16):.4f}, 50%={x_med:.4f}, 84%={quantile(0.84):.4f}, 90%={quantile(0.90):.4f}, 97.5%={quantile(0.975):.4f}")
    print(f"  (ref:        16%=1.010,  50%=1.111,  84%=1.570,  90%=1.849,  97.5%=3.077)")
    print(f"  median gN(r)/gN(s) = {x_med**-2:.4f} ({math.log10(x_med**-2):+.3f} dex)  (ref: 0.810, -0.09 dex)")
    print(f"  P(x <= 1.2) = {1.0 - tail_gt(1.2):.4f}  (ref: 0.626)")
    print(f"  Fixed-r isotropic: median 1/sin(60 deg) = {1.0/math.sin(math.pi/3):.4f} (ref 1.155), <(s/r)^2> = 2/3 = {2/3:.4f}")
    print("  P(r > r_M | s/r_M = q) = P(x > 1/q):")
    refs = {0.055: 0.0002, 0.14: 0.0027, 0.3: 0.020, 0.5: 0.080, 0.7: 0.212, 0.8: 0.325}
    for q, rv in refs.items():
        print(f"    q={q:5.3f}: P(r>r_M)={tail_gt(1.0/q):.4f}  (ref: {rv:.4f})")

    # Independent MC positive control (r^-1.6 prior) and negative control (flat prior)
    rng = np.random.default_rng(271828182)
    N = 10_000_000
    # Positive control: P(r) \propto r^-1.6 on [0.2, 20.0] (inverse CDF)
    rmin, rmax, alpha = 0.2, 20.0, 1.6
    u = rng.random(N)
    p1 = 1.0 - alpha
    r_pos = ((rmax ** p1 - rmin ** p1) * u + rmin ** p1) ** (1.0 / p1)
    cos_i = rng.uniform(-1.0, 1.0, size=N)
    sin_i = np.sqrt(1.0 - cos_i * cos_i)
    s_pos = r_pos * sin_i
    mask = (s_pos > 0.9) & (s_pos < 1.1)
    x_pos = r_pos[mask] / s_pos[mask]
    print(f"  MC positive control (r^-1.6, 0.9<s<1.1, n={mask.sum()}): med x={np.median(x_pos):.4f}, P(x>1/0.7)={np.mean(x_pos > 1/0.7):.4f} (quad: 1.111, 0.212)")

    # Negative control: flat prior P(r) = const on [0.2, 20.0]
    r_neg = rng.uniform(rmin, rmax, size=N)
    s_neg = r_neg * sin_i
    mask_n = (s_neg > 0.9) & (s_neg < 1.1)
    x_neg = r_neg[mask_n] / s_neg[mask_n]
    print(f"  MC negative control (flat r, 0.9<s<1.1, n={mask_n.sum()}): med x={np.median(x_neg):.4f}, P(x>1/0.7)={np.mean(x_neg > 1/0.7):.4f} (ref: 1.378, 0.477)")


if __name__ == "__main__":
    main()
