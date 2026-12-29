"""Independent verification script for pool/legacy-10c91ee38754
(esr-expansion-ii-5: H(z)^2 = |theta_0|^(|theta_1|^x), Bartlett et al. arXiv:2211.11461v2 p. 9).

Single-threaded, pure Python stdlib, zero bare asserts.
"""

import math


def simpson(fn, lo, hi, n):
    h = (hi - lo) / n
    s = fn(lo) + fn(hi)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * fn(lo + i * h)
    return s * h / 3.0


def bisect(fn, lo, hi):
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if fn(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def fd_kinematics(y_fn, x, eps=1e-4):
    y0 = y_fn(x)
    yp = (y_fn(x + eps) - y_fn(x - eps)) / (2.0 * eps)
    ypp = (y_fn(x + eps) - 2.0 * y0 + y_fn(x - eps)) / (eps * eps)
    return -1.0 + 0.5 * x * yp / y0, 1.0 - x * yp / y0 + 0.5 * x * x * ypp / y0


def main():
    MPC_KMS_GYR = 977.79222168
    C_KMS = 299792.458
    th0, th1 = 1898.47, 1.14
    l0, l1 = 3591.09, 1773.63

    A = math.log(th0)
    B = th1
    beta = math.log(B)
    H0 = math.exp(0.5 * A * B)
    H_fut = math.sqrt(th0)
    u0 = A * beta * B
    q0 = -1.0 + 0.5 * u0
    w0 = -1.0 + u0 / 3.0
    j0 = 1.0 - u0 + 0.5 * u0 * (u0 + beta)
    q0_fd, j0_fd = fd_kinematics(lambda x: math.exp(A * (B ** x)), 1.0)
    z_q0 = bisect(lambda x: A * beta * x * (B ** x) - 2.0, 1.0, 5.0) - 1.0
    z_rad = bisect(lambda x: A * beta * x * (B ** x) - 4.0, 1.0, 5.0) - 1.0
    z_dec = bisect(lambda x: A * beta * x * (B ** x) - 6.0, 1.0, 5.0) - 1.0

    h0t0_a = simpson(lambda x: math.exp(-0.5 * A * ((B ** x) - B)) / x, 1.0, 40.0, 12000)
    h0t0_b = simpson(lambda x: math.exp(-0.5 * A * ((B ** x) - B)) / x, 1.0, 60.0, 18000)
    t0 = (MPC_KMS_GYR / H0) * h0t0_a
    chi_a = (C_KMS / H0) * simpson(lambda x: math.exp(-0.5 * A * ((B ** x) - B)), 1.0, 40.0, 12000)
    chi_b = (C_KMS / H0) * simpson(lambda x: math.exp(-0.5 * A * ((B ** x) - B)), 1.0, 60.0, 18000)

    H0_l = math.sqrt(l0 + l1)
    Om_l, Ol_l = l1 / (l0 + l1), l0 / (l0 + l1)
    t0_l = (MPC_KMS_GYR * 2.0 / (3.0 * H0_l * math.sqrt(Ol_l))) * math.asinh(math.sqrt(Ol_l / Om_l))
    chi_l = simpson(lambda s: 2.0 * C_KMS / math.sqrt(l0 * (s ** 6) + l1), 0.0, 1.0, 8000)
    z_q0_l = (2.0 * Ol_l / Om_l) ** (1.0 / 3.0) - 1.0

    h226 = math.exp(0.5 * A * (B ** 3.261))
    hl226 = math.sqrt(l0 + l1 * (3.261 ** 3))
    w226 = -1.0 + (A * beta * 3.261 * (B ** 3.261)) / 3.0
    dL_e = 3.261 * simpson(lambda zz: C_KMS / math.exp(0.5 * A * (B ** (1.0 + zz))), 0.0, 2.261, 4000)
    dL_l = 3.261 * simpson(lambda zz: C_KMS / math.sqrt(l0 + l1 * ((1.0 + zz) ** 3)), 0.0, 2.261, 4000)
    dmu226 = 5.0 * math.log10(dL_e / dL_l)
    h10 = math.exp(0.5 * A * (B ** 11.0))
    hl10 = math.sqrt(l0 + l1 * (11.0 ** 3))
    z_ovf_H2 = math.log(math.log(1.7976931348623157e308) / A) / beta - 1.0
    z_ovf_H = math.log(2.0 * math.log(1.7976931348623157e308) / A) / beta - 1.0
    log10_B1090 = 1090.0 * math.log10(B)
    log10_H_cmb = (0.5 * A / math.log(10.0)) * (B ** 1090.0)
    log10_r1_cmb = 0.5 * (math.log10(5345.02) + 1090.0 * math.log10(1090.0))

    print("=== 1. II-5 kinematics & detonation ===")
    print(f"  H0={H0:.3f} H_fut={H_fut:.3f} q0={q0:+.4f} (fd err={abs(q0-q0_fd):.2e}) w0={w0:+.4f} j0={j0:+.4f} (fd err={abs(j0-j0_fd):.2e})")
    print(f"  z_q0={z_q0:.4f} (LCDM {z_q0_l:.4f}) z_rad={z_rad:.4f} z_DEC={z_dec:.6f}")
    print(f"  H0*t0={h0t0_a:.10f} (grid diff={abs(h0t0_a-h0t0_b):.2e}) t0={t0:.4f} Gyr (LCDM {t0_l:.4f}, diff={t0-t0_l:+.4f})")
    print(f"  chi(inf)={chi_a:.2f} Mpc (grid diff={abs(chi_a-chi_b):.2e}) LCDM={chi_l:.2f} ratio={chi_a/chi_l:.4f}x")
    print(f"  z=2.261: H={h226:.2f} vs {hl226:.2f} ({h226/hl226:.4f}x) w={w226:+.3f} dmu={dmu226:+.4f} mag")
    print(f"  z=10: H={h10:.2f} vs {hl10:.2f} ({h10/hl10:.2f}x)")
    print(f"  float64 overflow: H^2 at z={z_ovf_H2:.2f}, H at z={z_ovf_H:.2f}")
    print(f"  CMB z=1089: 1.14^1090=10^{log10_B1090:.4f}, log10(H)={log10_H_cmb:.4e} vs Rank 1 log10(H)={log10_r1_cmb:.4f} (ratio={log10_H_cmb/log10_r1_cmb:.3e})")

    print("=== 2. Unit-rescaling H -> H/100 (y -> 1e-4 y) ===")
    y0_h = (H0 ** 2) * 1e-4
    y226_h = (h226 ** 2) * 1e-4
    print(f"  y_h(0)={y0_h:.6f} (<1) y_h(2.261)={y226_h:.6f} (>1)")

    print("=== 3. MDL & comparison ===")
    print(f"  5*ln(3)={5*math.log(3):.6f}, sum={701.88+5.49+12.64:.2f} (printed 720.02, +p/2 -> 721.02)")


if __name__ == "__main__":
    main()
