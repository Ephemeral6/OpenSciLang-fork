#!/usr/bin/env python3
"""Independent verification for pool/legacy-84e9de13c0df (Descartes half-chord Snell's law)."""

from fractions import Fraction as F
import math
import platform


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def main() -> None:
    print(f"Platform: {platform.system()} {platform.release()}, Python {platform.python_version()}")

    print("\n[1] Air -> water positive example (n1:n2 = 3:4, R = 100)")
    h2_exact = F(3 * 87, 4)
    h2_floor = (3 * 87) // 4
    check(h2_exact == F(261, 4) and 4 * h2_floor == 260 != 261, "h1=87 failed")
    s87 = 3 * 87 / 400
    s60 = 3 * math.sin(math.radians(60)) / 4
    t60 = math.asin(s60)
    ok_air = sum(1 for h in range(101) if 3 * h <= 4 * 100)
    check(ok_air == 101, "air->water count failed")
    print(f"  h1=87: h2={h2_exact} ({float(h2_exact):.2f}), floor={h2_floor} (4*65=260!=261), theta2={math.degrees(math.asin(s87)):.2f} deg")
    print(f"  60 deg: sin(theta2)={s60:.6f}, theta2={math.degrees(t60):.2f} deg, resid={4*math.sin(t60)-3*math.sin(math.radians(60)):.3e}, valid h1={ok_air}/101")

    print("\n[2] Glass -> air TIR failure example A (n1:n2 = 3:2, R = 100)")
    s45 = 1.5 * math.sin(math.radians(45))
    tc = math.degrees(math.asin(2 / 3))
    ok_g = [h for h in range(101) if 3 * h <= 2 * 100]
    check(len(ok_g) == 67 and ok_g[-1] == 66 and (101 - len(ok_g)) == 34 and 3 * 71 == 213 > 200, "glass->air failed")
    print(f"  45 deg: n1/n2*sin(45)={s45:.6f} > 1; theta_c={tc:.2f} deg; h1=71 -> 3*71=213 > 200; valid h1=0..{ok_g[-1]} ({len(ok_g)} valid, {101-len(ok_g)} TIR)")

    print("\n[3] Numerical failure example B: critical-angle float overshoot")
    v = 0.13 * math.sin(math.asin(0.11 / 0.13)) / 0.11
    err_msg = None
    try:
        math.asin(v)
    except ValueError as e:
        err_msg = str(e)
    check(F(13, 100) * F(11, 13) == F(11, 100), "exact grazing equality failed")
    print(f"  (0.13, 0.11): float={v:.17f}, asin error={err_msg!r}, exact Fraction equal=True")

    def count_over(fn):
        n = c = 0
        first = None
        for a in range(1, 400):
            for b in range(1, a):
                n += 1
                try:
                    val = fn(a, b)
                except ValueError:
                    val = 2.0
                if val > 1.0:
                    c += 1
                    if first is None:
                        first = (a, b)
        return n, c, first

    r_div = count_over(lambda a, b: (a / 100) * math.sin(math.asin((b / 100) / (a / 100))) / (b / 100))
    r_int = count_over(lambda a, b: a * math.sin(math.asin(b / a)) / b)
    print(f"  float (a/100,b/100) sweep: total={r_div[0]}, >1={r_div[1]}, first={r_div[2]}")
    print(f"  float (a,b)         sweep: total={r_int[0]}, >1={r_int[1]}, first={r_int[2]}")

    print("\n[4] Angle ratio vs sine ratio (n = 3/2) & u8 product bound")
    for deg in (10, 30, 60, 80):
        th1 = math.radians(deg)
        th2 = math.asin(math.sin(th1) / 1.5)
        print(f"  theta1={deg:2d} deg: angle_ratio={th1/th2:.5f}, sine_ratio={math.sin(th1)/math.sin(th2):.5f}")
    check(255 * 255 == 65025 and 65025 <= 65535, "u16 bound failed")
    print(f"  u8 max product: 255*255={255*255} <= 65535 (u16 max)")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
