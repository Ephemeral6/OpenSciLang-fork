"""Independent pure-stdlib Python Fraction oracle for legacy-acffad3fd08d.

Verifies the Newton (1701) cooling three-way trichotomy, AM-GM separation,
ambient-shift invariance, Stefan-Boltzmann radiative factor, overflow bounds,
[0..20]^3 enumeration, and mutant mismatch counts reported for kernel/cooling/.
Does not execute any upstream/author scripts or run Rattle/Bazel.
"""

from fractions import Fraction
from itertools import product


def strict_dec_pos(d0: int, d1: int, d2: int) -> bool:
    return 0 < d2 < d1 < d0


def geo_rat(d0: int, d1: int, d2: int) -> bool:
    return strict_dec_pos(d0, d1, d2) and Fraction(d1, d0) == Fraction(d2, d1)


def rad_rat(d0: int, d1: int, d2: int) -> bool:
    return strict_dec_pos(d0, d1, d2) and Fraction(d1, d0) < Fraction(d2, d1)


def sub_rat(d0: int, d1: int, d2: int) -> bool:
    return strict_dec_pos(d0, d1, d2) and Fraction(d2, d1) < Fraction(d1, d0)


def linear_nat(d0: int, d1: int, d2: int) -> bool:
    return d2 < d1 < d0 and d0 + d2 == 2 * d1


def geo_above_ambient_rat(t0: int, t1: int, t2: int, ta: int) -> bool:
    return ta < t2 < t1 < t0 and geo_rat(t0 - ta, t1 - ta, t2 - ta)


def rad_factor(t_k: int, ta_k: int) -> int:
    return (t_k * t_k + ta_k * ta_k) * (t_k + ta_k)


def main() -> None:
    print("== 1. Integer overflow bounds ==")
    u16_max = (1 << 16) - 1
    u32_max = (1 << 32) - 1
    u64_max = (1 << 64) - 1
    u16_sq = u16_max * u16_max
    rad_max = rad_factor(u16_max, u16_max)
    assert u16_sq == 4_294_836_225 <= u32_max
    assert rad_max == 4 * (u16_max**3) == 1_125_848_368_021_500 <= u64_max
    assert 300 * 300 == 90_000 > u16_max
    print(f"  u16_max^2 = {u16_sq:,} < 2^32 ({1<<32:,})")
    print(f"  rad_factor(u16_max, u16_max) = {rad_max:,} < 2^64 ({1<<64:,})")
    print(f"  u16 overflow witness (300, 300): {300*300:,} > {u16_max:,}")

    print("\n== 2. Physical & historical witnesses ==")
    assert geo_rat(4, 2, 1) and not linear_nat(4, 2, 1)
    assert linear_nat(4, 2, 0) and not geo_rat(4, 2, 0) and not sub_rat(4, 2, 0) and not rad_rat(4, 2, 0)
    assert linear_nat(5, 3, 1) and sub_rat(5, 3, 1) and not geo_rat(5, 3, 1) and not rad_rat(5, 3, 1)
    print("  (4,2,1) geometric, not linear; (4,2,0) linear, excluded from strict pos; (5,3,1) linear => sub-geometric")

    assert geo_above_ambient_rat(100, 60, 40, 20)
    assert geo_above_ambient_rat(373, 333, 313, 293)
    assert not geo_rat(100, 60, 40)
    print("  Error B ambient shift: (100,60,40)@Ta=20 and (373,333,313)@293 geometric; raw (100,60,40): 60^2=3600 != 4000")

    q01 = Fraction(472, 990)
    q12 = Fraction(324, 472)
    d0_back = Fraction(472 * 472, 324)
    assert rad_rat(990, 472, 324) and not geo_rat(990, 472, 324)
    assert q01 < q12 and d0_back < 990
    rf_1273 = rad_factor(1273, 283)
    rf_283 = 4 * (283**3)
    rf_ratio = Fraction(rf_1273, rf_283)
    assert rf_ratio > 29
    print(
        f"  1000 C iron slab (990,472,324): q01={q01} ({float(q01):.6f}) < q12={q12} ({float(q12):.6f}), "
        f"d0_geom={d0_back} ({float(d0_back):.2f} K) < 990 K"
    )
    print(
        f"  rad_factor(1273, 283) = {rf_1273:,}, small-excess 4*283^3 = {rf_283:,}, "
        f"ratio = {float(rf_ratio):.4f}x (> 29x)"
    )

    print("\n== 3. Exhaustive [0..20]^3 cube (9,261 triples) ==")
    total = strict_pos = cnt_geo = cnt_rad = cnt_sub = cnt_lin = cnt_lin_pos = 0
    m_conflate = m_zero_t = m_flip_rad = m_drop_dec = 0
    for d0, d1, d2 in product(range(21), repeat=3):
        total += 1
        g, r, s, lin = geo_rat(d0, d1, d2), rad_rat(d0, d1, d2), sub_rat(d0, d1, d2), linear_nat(d0, d1, d2)
        # Cleared-denominator equivalence
        assert g == (strict_dec_pos(d0, d1, d2) and d1 * d1 == d0 * d2)
        assert r == (strict_dec_pos(d0, d1, d2) and d1 * d1 < d0 * d2)
        assert s == (strict_dec_pos(d0, d1, d2) and d0 * d2 < d1 * d1)
        if lin:
            cnt_lin += 1
        if strict_dec_pos(d0, d1, d2):
            strict_pos += 1
            assert int(g) + int(r) + int(s) == 1
            cnt_geo += int(g)
            cnt_rad += int(r)
            cnt_sub += int(s)
            if lin:
                cnt_lin_pos += 1
                assert s and not g and not r
        if (strict_dec_pos(d0, d1, d2) and d0 + d2 == 2 * d1) != g:
            m_conflate += 1
        if (d2 < d1 < d0 and d0 * d2 < d1 * d1) != s:
            m_zero_t += 1
        if (strict_dec_pos(d0, d1, d2) and d1 * d1 > d0 * d2) != r:
            m_flip_rad += 1
        if (d2 > 0 and d1 > 0 and d0 > 0 and d1 * d1 == d0 * d2) != g:
            m_drop_dec += 1

    print(f"  Total triples: {total:,}")
    print(f"  StrictDecreasingPos: {strict_pos:,} (= {cnt_geo} geo + {cnt_rad} rad + {cnt_sub} sub)")
    print(f"  Linear triples: {cnt_lin} ({cnt_lin_pos} strictly positive, all in sub-geometric by AM-GM)")
    assert (total, strict_pos, cnt_geo, cnt_rad, cnt_sub, cnt_lin, cnt_lin_pos) == (
        9261, 1140, 11, 358, 771, 100, 90
    )

    print("\n== 4. Mutant mismatch counts ==")
    m_ambient = 0
    for ta in range(1, 6):
        for d0 in range(1, 13):
            for d1 in range(1, d0):
                for d2 in range(1, d1):
                    t0, t1, t2 = d0 + ta, d1 + ta, d2 + ta
                    if geo_above_ambient_rat(t0, t1, t2, ta) != geo_rat(t0, t1, t2):
                        m_ambient += 1

    print(f"  conflate_linear_with_geometric: {m_conflate} (claimed 101)")
    print(f"  allow_zero_temp: {m_zero_t} (claimed 190)")
    print(f"  flip_radiative_ineq: {m_flip_rad} (claimed 1129)")
    print(f"  drop_strict_decreasing: {m_drop_dec} (claimed 31)")
    print(f"  forget_ambient_subtraction (ta=1..5, d0=1..12): {m_ambient} (claimed 33)")
    assert (m_conflate, m_zero_t, m_flip_rad, m_drop_dec, m_ambient) == (101, 190, 1129, 31, 33)
    print("  ALL INDEPENDENT ORACLE CHECKS PASSED")


if __name__ == "__main__":
    main()
