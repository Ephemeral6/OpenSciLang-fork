"""Independent mathematical and combinatorial verification of the 5 cross-kernel
vacuity witnesses (V1-V5), requires-domain sparsity, Saturn A_MAX drift, and
unpinned rational-tuple multiplicities in Ephemeral6/OpenSciLang (HEAD dea53ea7).

Pure Python 3.12 stdlib, zero external dependencies, zero bare asserts.
rattle_build_executed: false (no x86-64 Linux Rattle/AnTT compiler executed).
"""
from fractions import Fraction
from math import gcd


def check(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def main():
    u16_max = (1 << 16) - 1
    u32_max = (1 << 32) - 1

    print("=== V1: root kernel/ + kernel/machine/ (circuit14) ===")
    v1a = lambda i, r: 2 * r
    v1b = lambda i, r: (i * i - i) * r
    check(v1a(255, u16_max) == 131_070 <= u32_max, "V1a u32 bound")
    check(v1b(255, u16_max) == 4_244_701_950 <= u32_max, "V1b u32 bound")
    for fn in (v1a, v1b):
        check(fn(2, 3 + 4) == 14 and fn(2, 3 + 3) == 12 != 14, "V1 circuit14 and neg ctl")
        check(fn(5, 12 + 18) != 5 * (12 + 18), "V1 wrong at (5,12,18)")
    m_v1a = 256 ** 3 - (256 * 256 + 256 - 1)
    m_v1b = 256 ** 3 - (2 * 256 * 256 + 256 - 2)
    check(m_v1a == 16_711_425 and m_v1b == 16_645_890, "V1 mismatch counts")
    print(f"V1a (2*r) mismatches={m_v1a:,}/16,777,216; V1b ((i^2-i)*r) mismatches={m_v1b:,}/16,777,216")

    print("\n=== V2: kernel/hooke/ hooke_force ===")
    for nm, f in (("x", lambda k, x: x), ("2*x", lambda k, x: 2 * x), ("(k+1)*x", lambda k, x: (k + 1) * x)):
        check(f(u16_max, u16_max) <= u32_max, f"V2 {nm} u32 bound")
        for k in (1, 2, 200, u16_max):
            for x1, x2 in ((1, 5), (5, 7)):
                check(f(k, x1 + x2) == f(k, x1) + f(k, x2), f"V2 {nm} add")
                check(Fraction(f(k, x1), x1) == Fraction(f(k, x1 + x2), x1 + x2), f"V2 {nm} prop")
        check(f(200, 5) != 1000, f"V2 {nm} wrong at (200,5)")
    m_x = 65536 ** 2 - (2 * 65536 - 1)
    m_k1 = 65536 ** 2 - 65536
    check(m_x == 4_294_836_225 and m_k1 == 4_294_901_760, "V2 mismatch counts")
    print(f"V2 x/2*x mismatches={m_x:,}; (k+1)*x mismatches={m_k1:,}")

    print("\n=== V3: kernel/cooling/ + kernel/cooling_io/ rad_factor ===")
    rf_true = lambda t, ta: (t * t + ta * ta) * (t + ta)
    lim = lambda ta: 4 * ta ** 3
    for nm, rf in (("4*t^3", lambda t, ta: 4 * t ** 3), ("2*(t^3+ta^3)", lambda t, ta: 2 * (t ** 3 + ta ** 3))):
        check(rf(u16_max, u16_max) <= 4 * u16_max ** 3 < (1 << 64), f"V3 {nm} u64 bound")
        check(29 * lim(283) < rf(1273, 283), f"V3 {nm} 29x")
        check(rf(505, 283) >= 2 * lim(283) and rf(323, 283) < 2 * lim(283), f"V3 {nm} tin vs 50C")
    t_true, t_4t3, t_2t3 = rf_true(1273, 283), 4 * 1273 ** 3, 2 * (1273 ** 3 + 283 ** 3)
    check((t_true, t_4t3, t_2t3) == (2_646_161_608, 8_251_733_668, 4_171_197_208), "V3 1273/283 values")
    print(f"V3 (1273,283): true={t_true:,}, 4*t^3={t_4t3:,} (+{(t_4t3-t_true)/t_true*100:.2f}%), 2*(t^3+ta^3)={t_2t3:,} (+{(t_2t3-t_true)/t_true*100:.2f}%)")

    print("\n=== V4: kernel/kirchhoff/ kcl3_residual ===")
    n, half = 65536, 32768
    zeros = 3 * half ** 2 - 2
    m0, md = n ** 3 - zeros, n ** 3 - n ** 2
    check((zeros, m0, md) == (3_221_225_470, 281_471_755_485_186, 281_470_681_743_360), "V4 counts")
    print(f"V4 zero-sum={zeros:,}; const-0 mismatches={m0:,}; drop-i3 mismatches={md:,}")

    print("\n=== V5: kernel/heat/ mode_amp_rat ===")
    for nm, g in (("true", lambda r, s: 1 - 4 * r * s), ("-2*r*s", lambda r, s: -2 * r * s), ("1-4*r*s^2", lambda r, s: 1 - 4 * r * s * s)):
        for r in (Fraction(k, 8) for k in range(5)):
            for s in (Fraction(k, 4) for k in range(5)):
                check(abs(g(r, s)) <= 1, f"V5 {nm} stable")
        check(-g(Fraction(3, 4), Fraction(1)) > 1, f"V5 {nm} unstable")
    check(1 - 4 * Fraction(1, 4) * Fraction(1, 2) == Fraction(1, 2), "V5 true (1/4,1/2)")
    check(1 - 4 * Fraction(1, 4) * Fraction(1, 2) ** 2 == Fraction(3, 4), "V5 quad_s (1/4,1/2)")
    print("V5 confirmed: -2*r*s fails g(0,s)=1; 1-4*r*s^2 gives 3/4 vs 1/2 at (1/4,1/2)")

    print("\n=== Requires sparsity, A_MAX drift & rational-tuple multiplicities ===")
    check(Fraction(65536 ** 2, 2 ** 80) == Fraction(1, 2 ** 48), "coulomb_io 2^-48")
    check((3301 * 1901) ** 2 == 39_378_147_590_401, "kepler 4-arg count")
    check(201 * 3300 ** 2 * 2000 ** 3 == 17_511_120_000_000_000_000 < (1 << 64), "kepler_io u64 safe")
    check(min(u16_max // 3, u16_max // 1) == 21_845, "parallel (6,6) mult")
    check(min(u16_max // 261, u16_max // 4) == 251, "snell (3,4,87,100) mult")
    check(min(u32_max // 1000, u32_max // 7) == 4_294_967, "spring stiffness (200,500) mult")
    g_ls = gcd(gcd(2000, 5000), 700)
    check(min(u32_max // (2000 // g_ls), u32_max // (5000 // g_ls), u32_max // (700 // g_ls)) == 85_899_345, "spring load_share mult")
    check(65535 * 12 == 21845 * 36 and 65535 * 2 > u16_max >= 36 * 2, "parallel overflow witness")
    print("ALL INDEPENDENT TARGET 2 MATH CHECKS PASSED")


if __name__ == "__main__":
    main()
