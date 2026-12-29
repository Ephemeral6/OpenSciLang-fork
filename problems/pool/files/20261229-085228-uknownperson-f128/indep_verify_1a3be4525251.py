#!/usr/bin/env python3
"""Independent verification for pool/legacy-1a3be4525251 (Liu et al. Appl. Sci. 2024, 14, 3673).

Uses exact Fraction arithmetic to check Eq. (7), Fig. 8 dry anchor 1.60 vs Fig. 4 0.49,
water-bridge contributions f(0.015) across all 5 parameter pairs, required B at A=0,
saturation increments 1/(A+B), and domain rejection controls.
"""

from fractions import Fraction

LA = Fraction(2, 100)   # 0.02 W/(m*C)
LW = Fraction(6, 10)    # 0.6  W/(m*C)


def lambda_eq7(n: Fraction, dry: Fraction, A: Fraction, B: Fraction, sr: Fraction) -> Fraction:
    if not (0 < n < 1 and 0 <= sr <= 1 and A >= 0 and B > 0 and dry > 0):
        raise ValueError(f"domain violation: n={n}, dry={dry}, A={A}, B={B}, sr={sr}")
    bridge = Fraction(0) if sr == 0 else sr / (A * sr + B)
    return (1 - n) * (dry + bridge) + n * sr * LW + n * (1 - sr) * LA


def main() -> None:
    n = Fraction(45, 100)
    s0 = Fraction(15, 1000)
    dry4 = Fraction(49, 100)
    dry8 = Fraction(160, 100)
    all_dry = Fraction(88, 100)

    params = {
        "PS14-H": (Fraction(25, 100), Fraction(12, 100)),
        "Sample A": (Fraction(25, 100), Fraction(5, 100)),
        "Silica": (Fraction(20, 100), Fraction(7, 100)),
        "Quartzite": (Fraction(24, 100), Fraction(9, 100)),
        "Fig8": (Fraction(177, 1000), Fraction(175, 1000)),
    }

    print("[A] Fig. 8 dry/saturated anchors via Eq. (7) (n=0.45)")
    l0 = lambda_eq7(n, dry8, *params["Fig8"], Fraction(0))
    l1 = lambda_eq7(n, dry8, *params["Fig8"], Fraction(1))
    l4 = lambda_eq7(n, dry4, Fraction(1), Fraction(1), Fraction(0))
    print(f"  lambda(0) = {l0} = {float(l0):.6f} W/(m*C)")
    print(f"  lambda(1) = {l1} = {float(l1):.6f} W/(m*C)")
    print(f"  Fig.4 dry4=0.49 -> lambda(0) = {l4} = {float(l4):.6f} W/(m*C)")
    print(f"  ratios: 1.60/0.49={float(dry8/dry4):.4f}, 1.60/0.88={float(dry8/all_dry):.4f}, lam8(0)/lam4(0)={float(l0/l4):.4f}")

    print("\n[B] Water-bridge term f(0.015), predicted lambda(0.015) from dry4=0.49, and full delta 1/(A+B)")
    max_f = Fraction(0)
    for name, (A, B) in params.items():
        f_s0 = s0 / (A * s0 + B)
        lam_s0 = lambda_eq7(n, dry4, A, B, s0)
        d_full = Fraction(1) / (A + B)
        if f_s0 > max_f:
            max_f = f_s0
        print(f"  {name:<10}: f(0.015)={float(f_s0):.6f}, lam(dry4,0.015)={float(lam_s0):.6f}, 1/(A+B)={float(d_full):.4f}")

    gap = dry8 - dry4
    b_max = s0 / gap
    print(f"  gap (1.60-0.49) = {float(gap):.2f}, max f(0.015) = {float(max_f):.6f} < 0.28 < {float(gap):.2f}")
    print(f"  B needed at A=0 to reach 1.60 within Sr=0.015: {b_max} = {float(b_max):.6f} (min B in Fig.5 = 0.05, ratio={float(b_max/Fraction(5,100)):.4f})")

    print("\n[C] Domain rejection controls")
    rejs = 0
    for args in [
        (Fraction(0), dry8, Fraction(2, 10), Fraction(1, 10), Fraction(1, 2)),
        (n, dry8, Fraction(2, 10), Fraction(0), Fraction(1, 2)),
        (n, dry8, Fraction(2, 10), Fraction(1, 10), Fraction(12, 10)),
        (n, Fraction(0), Fraction(2, 10), Fraction(1, 10), Fraction(1, 2)),
    ]:
        try:
            lambda_eq7(*args)
            raise AssertionError(f"Should reject {args}")
        except ValueError:
            rejs += 1
    assert rejs == 4 and l0 == Fraction(889, 1000) and l1 == Fraction(217, 80)
    print(f"  rejections: {rejs}/4 passed")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
