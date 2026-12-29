#!/usr/bin/env python3
"""Independent verification script for Massabo et al. (2019),
Coatings 9(3), 152 (doi:10.3390/coatings9030152),
and OpenSciLang legacy-273ae7260f43.

Pure Python 3.12 stdlib only. Zero bare asserts.
Uses 10-point Gauss-Legendre on 2500 subintervals (different quadrature
from the original record's 5-point on 2000 subintervals) for independent check.
"""

import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


# 10-point Gauss-Legendre nodes/weights on [-1, 1] (symmetric pairs)
GL10_HALF = [
    (0.14887433898163122, 0.29552422471475287),
    (0.43339539412924720, 0.26926671930999635),
    (0.67940956829902441, 0.21908636251598204),
    (0.86506336668898451, 0.14945134915058059),
    (0.97390652851717172, 0.06667134430868814),
]
GL10 = [(-x, w) for x, w in reversed(GL10_HALF)] + [(x, w) for x, w in GL10_HALF]


def omega_exact(sig: float, n: int = 1200) -> float:
    """Eq. (A1) with (A3) for beta=0, Sigma=E1/E2 >= 0, via s=tan(theta)."""
    if not (isinstance(sig, (int, float)) and not isinstance(sig, bool) and 0.0 <= sig < 1e6):
        raise ValueError("Sigma must be in [0, 1e6)")
    tot = 0.0
    h = 0.5 * math.pi / n
    for k in range(n):
        c = h * (k + 0.5)
        for x, w in GL10:
            th = c + 0.5 * h * x
            s = math.tan(th)
            if s > 20.0:
                # As s -> inf, e -> 0, t -> 1, q -> 1, A -> (sig+1)/2, B -> (sig+1)/2
                # integrand -> (1/cos(th)) * log(s/(r+1)) ≈ -1/(2*s*cos(th))
                r = math.sqrt(1.0 + s * s)
                tot += w * (0.5 * h) / math.cos(th) * math.log(s / (r + 1.0))
                continue
            if s < 1e-3:
                s2 = s * s
                sh = math.sinh(s)
                t = math.tanh(s)
                r = math.sqrt(1.0 + s2)
                # q = (sinh^2(s) - s^2) / sinh^2(s) = s^2/3 * (1 - s^2/5 + 2*s^4/63)
                q = (s2 / 3.0) * (1.0 - s2 / 5.0 + 2.0 * s2 * s2 / 63.0)
                num_a = t + r * s / (math.cosh(s) ** 2)
                # 1 - r*2s/sinh(2s) = (sinh(2s) - 2*r*s)/sinh(2s)
                # sinh(2s) = 2s + (4/3)s^3 + (4/15)s^5; 2*r*s = 2s + s^3 - (1/4)s^5
                num_b = ((s2 / 3.0 + (31.0 / 60.0) * s2 * s2) * s) / math.sinh(2.0 * s)
                a_val = 0.5 * (sig * t**3 + t * num_a / q)
                b_val = 0.5 * (sig * t + num_b / q)
                tot += w * (0.5 * h) / math.cos(th) * math.log(math.sqrt(a_val / b_val) * (s / t) / (r + 1.0))
                continue
            e = math.exp(-2.0 * s)
            t = (1.0 - e) / (1.0 + e)
            r = math.sqrt(1.0 + s * s)
            q = 1.0 - 4.0 * s * s * e / ((1.0 - e) ** 2)
            a_val = 0.5 * (sig * t**3 + t * (t + r * 4.0 * s * e / ((1.0 + e) ** 2)) / q)
            b_val = 0.5 * (sig * t + (1.0 - r * 4.0 * s * e / (1.0 - e * e)) / q)
            tot += w * (0.5 * h) / math.cos(th) * math.log(math.sqrt(a_val / b_val) * s / t / (r + 1.0))
    return 0.25 * math.pi - tot / math.pi


def main() -> None:
    deg = 180.0 / math.pi
    alpha = lambda s: (s - 1.0) / (s + 1.0)
    eq14 = lambda s: 0.5 * math.pi - (4.0 / 3.0) ** (1.0 / 6.0) * s ** (-1.0 / 3.0)
    eq15 = lambda s: 0.794 + 0.171 * s - 0.0934 * s * s
    eq16 = lambda s: 0.909 + 0.159 * alpha(s) + 0.0697 * alpha(s) ** 2 + 0.0421 * alpha(s) ** 3

    print("=== [1] Endpoint conversion check ===")
    print(f"  Sigma=0.4 -> alpha={alpha(0.4):+.4f}; Sigma=3.2 -> alpha={alpha(3.2):+.4f}")
    print(f"  alpha=-0.65 -> Sigma={(1-0.65)/(1+0.65):.4f}; alpha=+0.51 -> Sigma={(1+0.51)/(1-0.51):.4f}")

    print("\n=== [2] Reproduce Table 2 (17 omega values, 10-pt GL quadrature) ===")
    t2 = {
        -1.0: 0.794183, -0.999: 0.794268, -0.99: 0.795042, -0.9: 0.802955, -0.8: 0.812157,
        -0.6: 0.832039, -0.4: 0.854295, -0.2: 0.879592, 0.0: 0.908934, 0.2: 0.943943,
        0.4: 0.987518, 0.6: 1.045755, 0.8: 1.136137, 0.9: 1.214548, 0.99: 1.395760,
        0.998: 1.466932, 0.999: 1.48809,
    }
    max_err = 0.0
    for a, ref in t2.items():
        s = (1.0 + a) / (1.0 - a) if a != -1.0 else 0.0
        val = omega_exact(s)
        err = abs(val - ref)
        max_err = max(max_err, err)
        tol = 6e-6 if a == 0.999 else 6e-7
        check(err < tol, f"Table 2 alpha={a}: got {val}, ref {ref}")
    print(f"  All 17 Table 2 omega values matched; max|diff|={max_err:.3e} rad")

    print("\n=== [3] 0.2 deg crossings for Eqs. (14), (15), (16) ===")
    def bisect_edge(fn, ins, out):
        for _ in range(36):
            mid = math.sqrt(ins * out)
            if abs(fn(mid) - omega_exact(mid)) * deg < 0.2:
                ins = mid
            else:
                out = mid
        return ins

    e14 = bisect_edge(eq14, 1e4, 10.0)
    e15 = bisect_edge(eq15, 0.01, 1.0)
    e16_lo = bisect_edge(eq16, 1.0, 0.1)
    e16_hi = bisect_edge(eq16, 1.0, 10.0)
    err_15_04 = abs(eq15(0.4) - omega_exact(0.4)) * deg
    err_16_04 = abs(eq16(0.4) - omega_exact(0.4)) * deg
    err_16_32 = abs(eq16(3.2) - omega_exact(3.2)) * deg
    print(f"  Eq.(14): Sigma*={e14:.2f} (alpha*={alpha(e14):.4f})")
    print(f"  Eq.(15): Sigma*={e15:.5f} (alpha*={alpha(e15):.4f}), err(0.4)={err_15_04:.5f} deg")
    print(f"  Eq.(16): Sigma*=[{e16_lo:.4f}, {e16_hi:.4f}], alpha*=[{alpha(e16_lo):.4f}, {alpha(e16_hi):.4f}]")
    print(f"  Eq.(16) err(0.4)={err_16_04:.4f} deg, err(3.2)={err_16_32:.4f} deg")
    check(274 < e14 < 275 and 0.399 < e15 < 0.4, "e14/e15")
    check(0.206 < e16_lo < 0.207 and 3.138 < e16_hi < 3.139, "e16 crossings")
    check(err_16_32 > 0.21 and err_16_04 < 0.04, "e16 endpoints")

    print("\n=== [4] Tables 3-5 bracketed beta=0 values & FE discrepancy ===")
    d2 = {-0.99: 0.418335, -0.9: 0.430885, -0.8: 0.445719, -0.6: 0.478693, -0.4: 0.517208,
          -0.2: 0.563241, 0.0: 0.619981, 0.2: 0.693045, 0.4: 0.793630, 0.6: 0.949054,
          0.8: 1.258612, 0.9: 1.637033, 0.99: 3.676521, 0.998: 6.33202}
    t3 = {-0.99: 45.553, -0.9: 46.006, -0.8: 46.533, 0.8: 65.096, 0.9: 69.588,
          0.99: 79.971, 0.998: 84.049, 0.999: 85.261}
    t4 = [5.634, 5.252, 4.818, 3.920, 2.978, 1.993, 0.963, -0.107, -1.208, -2.301, -3.238, -3.427, -2.284, -1.436]
    t5 = [1.597, 1.617, 1.641, 1.696, 1.762, 1.845, 1.951, 2.093, 2.298, 2.628, 3.317, 4.193, 9.089, 15.559]
    for a, v in t3.items():
        check(abs(t2[a] * deg - v) < 6e-4, f"T3 {a}")
    for (a, d), pv, fv in zip(d2.items(), t4, t5):
        check(abs((t2[a] - math.atan(2.0 * d)) * deg - pv) < 6e-4, f"T4 {a}")
        check(abs(math.sqrt(6.0 * d * d + 1.5) - fv) < 1.1e-3, f"T5 {a}")
    print(f"  Table 3 FE alpha=-0.99: min gap = {t3[-0.99] - 45.25:.3f} deg (> 0.2 deg)")
    print(f"  Table 3 [25] alpha=+0.8: min gap = {65.65 - t3[0.8]:.3f} deg (> 0.5 deg)")
    print(f"  Table 5 alpha=0.998 from delta=6.33202: {math.sqrt(6*6.33202**2+1.5):.3f} vs printed 15.559")
    print("ALL W6-T3 CHECKS PASSED.")


if __name__ == "__main__":
    main()
