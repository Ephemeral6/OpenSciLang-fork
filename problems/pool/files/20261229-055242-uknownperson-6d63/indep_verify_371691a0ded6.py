"""Independent verification script for pool/legacy-371691a0ded6
(esr-expansion-i-2: H(z)^2 = |theta_0|^(x^theta_1), Bartlett et al. arXiv:2211.11461v2 p. 9).

Single-threaded, pure Python stdlib, zero bare asserts.
"""

import math


def simpson(fn, lo, hi, n):
    h = (hi - lo) / n
    s = fn(lo) + fn(hi)
    for i in range(1, n):
        s += (4.0 if i % 2 else 2.0) * fn(lo + i * h)
    return s * h / 3.0


def fd_kinematics(y_fn, x, eps=1e-4):
    y0 = y_fn(x)
    yp = (y_fn(x + eps) - y_fn(x - eps)) / (2.0 * eps)
    ypp = (y_fn(x + eps) - 2.0 * y0 + y_fn(x - eps)) / (eps * eps)
    return -1.0 + 0.5 * x * yp / y0, 1.0 - x * yp / y0 + 0.5 * x * x * ypp / y0


def main():
    MPC_KMS_GYR = 977.79222168
    C_KMS = 299792.458
    print("=== 1. Table I vs Table II Rank 2: |theta_0|^(x^theta_1) ===")
    refs = [
        ("Table I  (CC)", 3982.43, 0.22, 3164.02, 1481.71),
        ("Table II (SN)", 5280.11, 0.16, 3591.09, 1773.63),
    ]
    for lbl, th0, th1, l0, l1 in refs:
        A = math.log(th0)
        H0 = math.sqrt(th0)
        Ab = A * th1
        q0 = -1.0 + 0.5 * Ab
        w0 = -1.0 + Ab / 3.0
        j0 = 1.0 - 1.5 * Ab + 0.5 * Ab * (Ab + th1)
        q0_fd, j0_fd = fd_kinematics(lambda x, a=A, b=th1: math.exp(a * (x ** b)), 1.0)
        z_q0 = (2.0 / Ab) ** (1.0 / th1) - 1.0
        z_rad = (4.0 / Ab) ** (1.0 / th1) - 1.0
        z_dec = (6.0 / Ab) ** (1.0 / th1) - 1.0

        def age_int(v, a=A):
            return math.exp(-0.5 * a / v) / v if v > 1e-12 else 0.0

        def chi_int(v, a=A, b=th1):
            if v <= 1e-12:
                return 0.0
            arg = -0.5 * a * (1.0 / v - 1.0)
            return 0.0 if arg < -700.0 else (1.0 / b) * (v ** (-1.0 / b - 1.0)) * math.exp(arg)

        h0t0 = math.exp(0.5 * A) * (1.0 / th1) * simpson(age_int, 1e-6, 1.0, 8000)
        chi = (C_KMS / H0) * simpson(chi_int, 1e-5, 1.0, 12000)
        t0 = (MPC_KMS_GYR / H0) * h0t0
        H0_l = math.sqrt(l0 + l1)
        Om_l, Ol_l = l1 / (l0 + l1), l0 / (l0 + l1)
        t0_l = (MPC_KMS_GYR * 2.0 / (3.0 * H0_l * math.sqrt(Ol_l))) * math.asinh(math.sqrt(Ol_l / Om_l))
        chi_l = simpson(lambda s, c0=l0, c1=l1: 2.0 * C_KMS / math.sqrt(c0 * (s ** 6) + c1), 0.0, 1.0, 8000)
        z_q0_l = (2.0 * Ol_l / Om_l) ** (1.0 / 3.0) - 1.0

        h226 = math.exp(0.5 * A * (3.261 ** th1))
        hl226 = math.sqrt(l0 + l1 * (3.261 ** 3))
        dL_e = 3.261 * simpson(lambda zz, a=A, b=th1: C_KMS / math.exp(0.5 * a * ((1.0 + zz) ** b)), 0.0, 2.261, 4000)
        dL_l = 3.261 * simpson(lambda zz, c0=l0, c1=l1: C_KMS / math.sqrt(c0 + c1 * ((1.0 + zz) ** 3)), 0.0, 2.261, 4000)
        dmu = 5.0 * math.log10(dL_e / dL_l)
        h10 = math.exp(0.5 * A * (11.0 ** th1))
        hl10 = math.sqrt(l0 + l1 * (11.0 ** 3))
        log10_cmb = 0.5 * (A * (1090.0 ** th1) / math.log(10.0) - math.log10(l0 + l1 * (1090.0 ** 3)))
        print(f"  {lbl}: H0={H0:.3f} A*th1={Ab:.5f} q0={q0:+.4f} (fd {abs(q0-q0_fd):.2e}) w0={w0:+.4f} j0={j0:+.4f} (fd {abs(j0-j0_fd):.2e})")
        print(f"    z_q0={z_q0:.4f} (LCDM {z_q0_l:.4f}) z_rad={z_rad:.2f} z_DEC={z_dec:.2f}")
        print(f"    t0={t0:.4f} (LCDM {t0_l:.4f}, diff={t0-t0_l:+.4f}) chi={chi:.2f} (LCDM {chi_l:.2f}, ratio={chi/chi_l:.4f}x)")
        print(f"    z=2.261: H={h226:.2f} vs {hl226:.2f} ({h226/hl226:.4f}x, dmu={dmu:+.4f}) z=10: {h10:.2f} vs {hl10:.2f} ({h10/hl10:.4f}x) CMB=10^{log10_cmb:+.3f} ({10**log10_cmb:.6f}x)")

    # Cross checks mentioned in text: Table I base with th1=0.16
    A1 = math.log(3982.43)
    z_q0_mix = (2.0 / (A1 * 0.16)) ** (1.0 / 0.16) - 1.0
    cmb_mix = 10 ** (0.5 * (A1 * (1090.0 ** 0.16) / math.log(10.0) - math.log10(3164.02 + 1481.71 * (1090.0 ** 3))))
    A2 = math.log(5280.11)
    q10_ii = -1.0 + 0.5 * A2 * 0.16 * (11.0 ** 0.16)
    zw0_ii = (3.0 / (A2 * 0.16)) ** (1.0 / 0.16) - 1.0
    print(f"  Mixed (th0=3982.43, th1=0.16): z_q0={z_q0_mix:.4f}, CMB_ratio={cmb_mix:.6f}")
    print(f"  Table II: q(10)={q10_ii:.6f}, z(w_eff=0)={zw0_ii:.2f}")

    print("\n=== 2. Unit-rescaling H -> H/100 (y -> 1e-4 y) ===")
    print(f"  CC  z=0: {3982.43*1e-4:.6f}, z=0.07: {(3982.43**(1.07**0.22))*1e-4:.6f}, z=1.965: {(3982.43**(2.965**0.22))*1e-4:.6f}")
    print(f"  SN  z=0: {5280.11*1e-4:.6f}, z=2.261: {(5280.11**(3.261**0.16))*1e-4:.6f}")

    print("\n=== 3. Complexity=9 discrepancy & +p/2 ===")
    print(f"  9*ln(2)={9*math.log(2):.6f} > 5.49; 5*ln(3)={5*math.log(3):.6f}")
    print(f"  Table I sum={7.97+5.49+5.24:.2f} (+p/2 -> 19.70); Table II sum={705.11+5.49+8.41:.2f} (+p/2 -> 720.01 vs II-1 718.72, delta=+1.29)")


if __name__ == "__main__":
    main()
