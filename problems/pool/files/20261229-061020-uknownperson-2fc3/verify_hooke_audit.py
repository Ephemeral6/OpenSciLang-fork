"""Independent pure-stdlib Python Fraction oracle for legacy-a37a6dd73d2f.

Verifies the mathematical specifications, integer overflow bounds, historical
witnesses, and mutant-mismatch counts reported for kernel/hooke/.
Does not execute any upstream/author scripts or run Rattle/Bazel.
"""

from fractions import Fraction
from itertools import product


def hooke_prop_rat(f1: int, x1: int, f2: int, x2: int, x_yield: int) -> bool:
    return (
        0 < x1 <= x_yield
        and 0 < x2 <= x_yield
        and f1 > 0
        and f2 > 0
        and Fraction(f1, x1) == Fraction(f2, x2)
    )


def hooke_prop_nat(f1: int, x1: int, f2: int, x2: int, x_yield: int) -> bool:
    return (
        0 < x1 <= x_yield
        and 0 < x2 <= x_yield
        and f1 > 0
        and f2 > 0
        and f1 * x2 == f2 * x1
    )


def elastic_energy_rat(k: int, x: int, x_yield: int, u: int) -> bool:
    return (
        k > 0
        and 0 < x <= x_yield
        and Fraction(u) == Fraction(1, 2) * Fraction(k * x * x)
    )


def elastic_energy_nat(k: int, x: int, x_yield: int, u: int) -> bool:
    return k > 0 and 0 < x <= x_yield and 2 * u == k * x * x


def hooke_above_baseline_rat(f1: int, l1: int, f2: int, l2: int, l0: int, x_yield: int) -> bool:
    return l0 < l1 and l0 < l2 and hooke_prop_rat(f1, l1 - l0, f2, l2 - l0, x_yield)


def main() -> None:
    print("== 1. Integer overflow bounds ==")
    u16_max = (1 << 16) - 1
    u32_max = (1 << 32) - 1
    u64_max = (1 << 64) - 1
    print(f"  u16_max^2 = {u16_max**2:,} < 2^32 ({1<<32:,}): {u16_max**2 <= u32_max}")
    print(f"  u16_max^3 = {u16_max**3:,} < 2^64 ({1<<64:,}): {u16_max**3 <= u64_max}")
    print(f"  u16_max^3 > u32_max ({u32_max:,}): {u16_max**3 > u32_max}")
    half_exact = Fraction(u16_max**3, 2)
    half_floor = (u16_max**3) // 2
    half_ceil = (u16_max**3 + 1) // 2
    print(f"  u16_max^3 / 2 = {float(half_exact):,.1f} (floor={half_floor:,}, ceil={half_ceil:,})")
    print(f"  u16 energy overflow witness (k=10, x=100): k*x^2 = {10 * 100 * 100:,} > {u16_max:,}")
    assert u16_max**2 <= u32_max and u16_max**3 <= u64_max
    assert half_ceil == 140_731_046_002_688
    assert 10 * 100 * 100 == 100_000 > u16_max

    print("\n== 2. Historical & physical witnesses ==")
    # Hooke 1678 helical spring 1..8 and watch-spring wheel 1..5 -> 10..50 deg
    assert hooke_prop_rat(1, 1, 2, 2, 8)
    assert hooke_prop_rat(2, 2, 8, 8, 8)
    assert hooke_prop_rat(1, 10, 5, 50, 50)
    print("  Hooke 1678 helical (1,1,2,2,8), (2,2,8,8,8) & watch wheel (1,10,5,50,50): PASS")

    # 20-ft steel wire proportional limit x_yield = 762 (7.62 mm * 100)
    assert hooke_prop_rat(1, 152, 4, 608, 762)
    assert not hooke_prop_rat(1, 152, 15, 1143, 762)
    print(
        f"  Steel wire: 4 kg (1,152,4,608,762) OK; 1.5x yield (1,152,15,1143,762) rejected "
        f"(note 1143/152 = {float(Fraction(1143, 152)):.4f}, rejected strictly by x2=1143 > 762)"
    )

    # Failure Mode A: zero-baseline & scale-pan tare (L0 = 100 mm)
    assert hooke_above_baseline_rat(1, 110, 2, 120, 100, 50)
    assert not hooke_prop_rat(1, 110, 2, 120, 200)
    assert not hooke_prop_rat(1, 15, 2, 25, 50)
    print(
        f"  Failure Mode A: subtracted (10,20) ratio={Fraction(20,10)}; "
        f"raw (110,120) ratio={Fraction(120,110)} ({float(Fraction(120,110)):.4f}); "
        f"pan-offset (15,25) ratio={Fraction(25,15)} ({float(Fraction(25,15)):.4f})"
    )

    # Elastic potential energy U = (1/2)*k*x^2
    assert elastic_energy_rat(10, 4, 10, 80)
    assert not elastic_energy_rat(10, 4, 10, 160)
    # Scaling U(2x) = 4*U(x)
    assert elastic_energy_rat(10, 8, 10, 320)
    print("  Elastic energy (k=10, x=4): U=80 OK, U=160 rejected; double ext x=8 -> U=320 (=4*80) OK")

    print("\n== 3. Exhaustive [0..8]^4 cube at x_yield = 6 ==")
    x_yield = 6
    total = 0
    valid = 0
    prop = 0
    rat_nat_mismatch = 0
    mono_uniq_mismatch = 0
    # Mutant mismatch counts on the same domain
    m_ignore_yield = 0
    m_allow_zero = 0
    m_wrong_cross = 0

    for f1, x1, f2, x2 in product(range(9), repeat=4):
        total += 1
        if f1 > 0 and f2 > 0 and 0 < x1 <= x_yield and 0 < x2 <= x_yield:
            valid += 1
        p_rat = hooke_prop_rat(f1, x1, f2, x2, x_yield)
        p_nat = hooke_prop_nat(f1, x1, f2, x2, x_yield)
        if p_rat != p_nat:
            rat_nat_mismatch += 1
        if p_rat:
            prop += 1
            if not (((x1 < x2) == (f1 < f2)) and ((x1 == x2) == (f1 == f2))):
                mono_uniq_mismatch += 1
        # ignore_yield_limit
        p_ign = f1 > 0 and f2 > 0 and x1 > 0 and x2 > 0 and f1 * x2 == f2 * x1
        if p_ign != p_rat:
            m_ignore_yield += 1
        # allow_zero_extension
        p_az = f1 > 0 and f2 > 0 and x1 <= x_yield and x2 <= x_yield and f1 * x2 == f2 * x1
        if p_az != p_rat:
            m_allow_zero += 1
        # wrong_cross_ratio
        p_wc = (
            f1 > 0 and f2 > 0 and 0 < x1 <= x_yield and 0 < x2 <= x_yield and f1 * x1 == f2 * x2
        )
        if p_wc != p_rat:
            m_wrong_cross += 1

    print(f"  Total quadruples: {total:,}")
    print(f"  Valid (f1,f2 in 1..8, x1,x2 in 1..6): {valid:,}")
    print(f"  HookeProportionalRat: {prop:,}")
    print(f"  Rat vs Nat mismatches: {rat_nat_mismatch}")
    print(f"  Monotonicity/uniqueness mismatches: {mono_uniq_mismatch}")
    assert total == 6561 and valid == 2304 and prop == 108
    assert rat_nat_mismatch == 0 and mono_uniq_mismatch == 0

    print("\n== 4. Mutant mismatch counts ==")
    # drop_half_in_energy: k in [1..10], x in [1..8], x_yield = 8
    m_drop_half = 0
    for k in range(1, 11):
        for x in range(1, 9):
            two_u = k * x * x
            if two_u % 2 == 0:
                u_true = two_u // 2
                if (u_true == two_u) != elastic_energy_rat(k, x, 8, u_true):
                    m_drop_half += 1
            if (two_u == two_u) != elastic_energy_rat(k, x, 8, two_u):
                m_drop_half += 1
    # forget_baseline_subtraction: l0 in [1..4], f1,f2 in [1..4], x1,x2 in [1..6], x_yield=10
    m_forget_base = 0
    for l0 in range(1, 5):
        for f1 in range(1, 5):
            for x1 in range(1, 7):
                for f2 in range(1, 5):
                    for x2 in range(1, 7):
                        l1, l2 = l0 + x1, l0 + x2
                        if hooke_above_baseline_rat(f1, l1, f2, l2, l0, 10) != hooke_prop_rat(f1, l1, f2, l2, 10):
                            m_forget_base += 1
    print(f"  ignore_yield_limit ([0..8]^4, x_yield=6): {m_ignore_yield} (claimed 52)")
    print(f"  allow_zero_extension ([0..8]^4, x_yield=6): {m_allow_zero} (claimed 64)")
    print(f"  wrong_cross_ratio ([0..8]^4, x_yield=6): {m_wrong_cross} (claimed 120)")
    print(f"  drop_half_in_energy (k=1..10, x=1..8, x_yield=8): {m_drop_half} (claimed 140)")
    print(f"  forget_baseline_subtraction (l0=1..4, f=1..4, x=1..6, x_yield=10): {m_forget_base} (claimed 144)")
    assert (m_ignore_yield, m_allow_zero, m_wrong_cross, m_drop_half, m_forget_base) == (52, 64, 120, 140, 144)
    print("  ALL INDEPENDENT ORACLE CHECKS PASSED")


if __name__ == "__main__":
    main()
