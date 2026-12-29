"""Independent verification of Edelman (2025) Caputo fractional logistic map
period-2 closed form, h=2 exact rational case, and l=2 kernel partial sums.
Pure Python 3.12 stdlib, zero external dependencies, zero bare asserts.
"""
from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def main():
    K = Fraction(9, 4)
    gK = lambda x: x - K * x * (1 - x)
    x1, x2 = Fraction(1, 3), Fraction(2, 3)
    check(gK(x1) == Fraction(-1, 6) and gK(x2) == Fraction(1, 6), "gK values")
    check(gK(x1) + gK(x2) == 0, "Eq. (11) sum == 0")
    check((x2 - x1) == 2 * gK(x2), "Eq. (10) diff == 2*gK(x2)")
    check(x1 + x2 == 1 and (x2 - x1) ** 2 == (K - 2) / K, "closed-form family")
    print(f"h=2, K=9/4: x1={x1}, x2={x2}, gK=({gK(x1)}, {gK(x2)}), sum=0, x2-x1=2*gK(x2)=1/3")

    for alpha, h, Kv in ((0.5, 1.0, 2.5), (0.5, 1.0, 3.0), (0.25, 1.0, 2.5), (0.9, 1.5, 3.2)):
        C = (2.0 / h) ** alpha
        s = (C + Kv - 1.0) / Kv
        d2 = (C + Kv - 1.0) * (Kv - 1.0 - C) / (Kv * Kv)
        d = math.sqrt(d2)
        xa, xb = (s - d) / 2.0, (s + d) / 2.0
        ga = xa - Kv * xa * (1.0 - xa)
        gb = xb - Kv * xb * (1.0 - xb)
        r10 = (xb - xa) - ((h / 2.0) ** alpha) * (-ga + gb)
        r11 = ga + gb
        check(abs(r10) < 1e-13 and abs(r11) < 1e-13, f"residuals at {(alpha, h, Kv)}")
        print(f"alpha={alpha}, h={h}, K={Kv}: |r10|={abs(r10):.2e}, |r11|={abs(r11):.2e}, d={d:.6f}")

    alpha = 0.5
    gamma_a = math.gamma(alpha)
    N = 10000
    U = [0.0] * (N + 2)
    U[1] = gamma_a
    for n in range(1, N + 1):
        U[n + 1] = U[n] * (n + alpha - 1.0) / n
    s12_p = sum(U[2 * k] - U[2 * k + 1] for k in range(N // 2))
    s22_p = sum(U[2 * k + 1] - U[2 * k + 2] for k in range(N // 2))
    exact = gamma_a * (2.0 ** (-alpha))
    check(abs(s12_p + exact) < 0.01 and abs(s22_p - exact) < 0.01, "S12/S22 convergence")
    print(f"S12(N={N})={s12_p:.8f} vs {-exact:.8f}; S22(N={N})={s22_p:.8f} vs {exact:.8f}")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
