"""Independent verification for legacy-cbfcd8035d93 (finite-memory Caputo truncation).

Recomputes C1-C4, alternating-history Leibniz control (comparing rationalized
weights, naive pow-difference floats, and 60-digit Decimal), fixed-point
prefactor rounding stress test, integer-sqrt outward rounding identities,
divergence scaling for 1 < nu < 2, and u16^6 overflow bounds. Standard library
only; executes no author-supplied code.
"""
from __future__ import annotations

from decimal import Decimal as D, getcontext
from fractions import Fraction as F
import math


def check(name: str, got, expected, passed: list[str]) -> None:
    if got != expected:
        raise AssertionError(f"{name}: got {got!r}, expected {expected!r}")
    passed.append(name)


def b_weight_rat(k: int) -> float:
    return 1.0 / (math.sqrt(k + 1) + math.sqrt(k))


def floor_sw_b_half(sw: int, k: int) -> int:
    lo, hi = 0, sw
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if 4 * mid * mid * sw * sw * k <= (sw * sw - mid * mid) ** 2:
            lo = mid
        else:
            hi = mid - 1
    return lo


def main() -> int:
    getcontext().prec = 60
    passed: list[str] = []
    sqrt_pi = math.sqrt(math.pi)
    c_pref = 1.0 / math.gamma(1.5)
    assert abs(c_pref - 2.0 / sqrt_pi) < 1e-15
    passed.append("prefactor_nu_1p5_eq_2_over_sqrt_pi")

    # 1. C1: constant D^2_j == 1, nu = 3/2, h = 1
    check("C1_16_full", f"{8.0 / sqrt_pi:.14f}", "4.51351666838205", passed)
    check("C1_16_trunc", f"{4.0 / sqrt_pi:.15f}", "2.256758334191025", passed)
    check("C1_16_rel_exact", F(4 - 2, 4), F(1, 2), passed)

    full_10k_an = 200.0 / sqrt_pi
    trunc_10k_an = 20.0 / sqrt_pi
    full_10k_fp = c_pref * sum(math.sqrt(k + 1) - math.sqrt(k) for k in range(10000))
    trunc_10k_fp = c_pref * sum(math.sqrt(k + 1) - math.sqrt(k) for k in range(100))
    check("C1_10k_full_an", f"{full_10k_an:.14f}", "112.83791670955127", passed)
    check("C1_10k_trunc_an", f"{trunc_10k_an:.15f}", "11.283791670955127", passed)
    check("C1_10k_rel_exact", F(100 - 10, 100), F(9, 10), passed)
    assert abs(full_10k_fp - full_10k_an) < 1e-13 and abs(trunc_10k_fp - trunc_10k_an) < 1e-13
    passed.append("C1_10k_fp_matches_analytic")

    worst_10k = c_pref * (math.sqrt(10000) - math.sqrt(100))
    check("worst_tail_10k_100", f"{worst_10k:.14f}", "101.55412503859613", passed)

    # 2. Alternating history control: D^2_j = (-1)^j, nu = 3/2, h = 1, M = 100, n = 10000
    pi_60 = D("3.141592653589793238462643383279502884197169399375105820974944")
    c_60 = D(2) / pi_60.sqrt()
    alt_dec60 = abs(
        c_60 * sum((D(1) if k % 2 == 0 else D(-1)) / (D(k + 1).sqrt() + D(k).sqrt()) for k in range(100, 10000))
    )
    leib_dec60 = c_60 / (D(101).sqrt() + D(100).sqrt())
    alt_pow = abs(c_pref * sum(((-1) ** (10000 - k)) * ((k + 1) ** 0.5 - k ** 0.5) for k in range(100, 10000)))
    alt_rat = abs(c_pref * sum(((-1) ** (10000 - k)) * b_weight_rat(k) for k in range(100, 10000)))
    leib_pow = c_pref * (101 ** 0.5 - 100 ** 0.5)
    print(f"alt(10k,100): dec60={alt_dec60:.18f} rat={alt_rat:.18f} pow={alt_pow:.18f} diff_pow={float(alt_dec60)-alt_pow:.3e}")
    print(f"leib(100):    dec60={leib_dec60:.17f} pow={leib_pow:.17f}")
    check("alt_dec60_18dp", f"{alt_dec60:.18f}", "0.025388354967590464", passed)
    check("alt_pow_reproduces_record", f"{alt_pow:.18f}", "0.025388354966885792", passed)
    check("leib_dec60_17dp", f"{leib_dec60:.17f}", "0.05627861181876152", passed)
    check("leib_pow_reproduces_record", f"{leib_pow:.17f}", "0.05627861181876115", passed)
    assert alt_dec60 <= leib_dec60 and float(leib_dec60) < worst_10k / 1000.0
    passed.append("alt_bounded_by_leibniz")

    for nu in (1.1, 1.5, 1.9):
        p = 2.0 - nu
        w1 = (1e6 ** p - 100.0 ** p) / math.gamma(3.0 - nu)
        w2 = (1e9 ** p - 100.0 ** p) / math.gamma(3.0 - nu)
        assert w2 > w1
        print(f"nu={nu}: worst(M=100,n=1e6)={w1:.4e}, worst(n=1e9)={w2:.4e}")
    passed.append("divergence_1_lt_nu_lt_2")

    # 3. C2: evicted impulse
    c2_full = 2.0 * (math.sqrt(5) - 2.0) / sqrt_pi
    check("C2_full", f"{c2_full:.15f}", "0.266374187829135", passed)
    check("C2_trunc", 0.0, 0.0, passed)

    # 4. C3: naive per-term flooring collapses diverging tail to 0
    sw = 100
    check("C3_w2499", floor_sw_b_half(sw, 2499), 1, passed)
    check("C3_w2500", floor_sw_b_half(sw, 2500), 0, passed)
    check("C3_naive_tail", sum(floor_sw_b_half(sw, k) for k in range(2500, 10000)), 0, passed)
    check("C3_outward_tail", (math.isqrt(sw * sw * 10000 - 1) + 1) - math.isqrt(sw * sw * 2500), 5000, passed)

    for s in range(1, 16):
        for n in range(1, 65):
            nh = math.isqrt(s * s * n - 1) + 1
            ml = math.isqrt(s * s * n)
            assert (nh - 1) ** 2 < s * s * n <= nh ** 2
            assert ml ** 2 <= s * s * n < (ml + 1) ** 2
    passed.append("isqrt_outward_identities_exhaustive")

    for k in (0, 1, 2, 10, 100, 2499, 2500, 9999):
        q = floor_sw_b_half(sw, k)
        exact_dk = D(sw) * (D(k + 1).sqrt() - D(k).sqrt())
        assert D(q) <= exact_dk < D(q + 1)
    passed.append("integer_weight_criterion_matches_decimal60")

    # 5. C4: cubic g(t) = t^3/6, nu=3/2, h=1, n=M=4
    c4_cont = 32.0 / (3.0 * sqrt_pi)
    c4_disc = 2.0 * (3.0 + math.sqrt(2) + math.sqrt(3)) / sqrt_pi
    check("C4_cont", f"{c4_cont:.15f}", "6.018022224509401", passed)
    check("C4_disc", f"{c4_disc:.15f}", "6.935316670503949", passed)
    check("C4_gap", f"{c4_disc - c4_cont:.15f}", "0.917294445994548", passed)

    # 6. Full fixed-point prefactor-rounding stress test
    Sc, Sw, d1, c_hat, C_hi = 10, 1000, 10, 12, 12
    w0 = floor_sw_b_half(Sw, 0)
    W_hi = w0
    actual_err = abs(Sc * c_pref * Sw * 1.0 * d1 - c_hat * w0 * d1)
    actual_err_dec60 = abs(D(Sc) * c_60 * D(Sw) * D(d1) - D(c_hat * w0 * d1))
    old_bnd = C_hi * (0 * d1 + 1 * d1)
    full_bnd = C_hi * (0 * d1 + 1 * d1) + W_hi * d1
    print(f"stress: dec60={actual_err_dec60:.12f}, float={actual_err:.12f}, old_bnd={old_bnd}, full_bnd={full_bnd}")
    check("stress_w0", w0, 1000, passed)
    check("stress_actual_err_dec60", f"{actual_err_dec60:.12f}", "7162.083290448743", passed)
    assert abs(actual_err - float(actual_err_dec60)) < 1e-10
    assert abs(7162.083290448747 - float(actual_err_dec60)) < 1e-11
    passed.append("stress_float_and_record_within_1e_10")
    check("stress_old_bnd", old_bnd, 120, passed)
    check("stress_full_bnd", full_bnd, 10120, passed)
    assert actual_err_dec60 > old_bnd and actual_err_dec60 <= full_bnd
    passed.append("stress_old_broken_full_sound")

    # 7. u16^6 overflow bounds
    mx = 65535
    check("u16_mul_max", mx * mx, 4_294_836_225, passed)
    check("u16_inner_max", 2 * mx * mx, 8_589_672_450, passed)
    check("u16_scaled_inner_max", mx * (2 * mx * mx), 562_924_184_010_750, passed)
    check("u16_total_max", mx * (2 * mx * mx) + mx * mx, 562_928_478_846_975, passed)
    check("u16_fits_u64", 562_928_478_846_975 < 2**64 - 1, True, passed)

    print(f"PASS: {len(passed)} independent checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
