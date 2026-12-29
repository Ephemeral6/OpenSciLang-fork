"""Independent verification of weak-coupling BCS Eq. (1) integer mK brackets
and domain/label controls for legacy-c21aa80b48ac (standard library only)."""

from decimal import Decimal, getcontext
from fractions import Fraction
import math
import time


def prove_e_bracket():
    """Exact rational bracket for Euler's number e via Taylor series + tail bound."""
    s_lo = Fraction(0)
    fact = 1
    N = 10
    for k in range(N + 1):
        if k > 0:
            fact *= k
        s_lo += Fraction(1, fact)
    # Strict tail bound: sum_{k>N} 1/k! < 1/(N! * N)
    s_hi = s_lo + Fraction(1, fact * N)
    assert Fraction(2718, 1000) < s_lo < s_hi < Fraction(2719, 1000)
    return s_lo, s_hi


def check_domain(theta_k, n):
    if type(theta_k) is not int or type(n) is not int:
        raise TypeError("must be non-bool int")
    if not (1 <= theta_k <= 65535 and 4 <= n <= 10):
        raise ValueError("out of domain theta_K=1..65535, n=4..10")


def tc_bracket_mk(theta_k, n):
    check_domain(theta_k, n)
    p1000 = 1000 ** n
    d_lo = 2719 ** n
    d_hi = 2718 ** n
    num = 1130 * theta_k * p1000
    lo = num // d_lo
    hi = (num + (d_hi - 1)) // d_hi
    return lo, hi, num, d_lo, d_hi


def accept_query(theta_k, n, tag):
    if tag != "thermodynamic":
        return False, "incompatible_criterion"
    try:
        check_domain(theta_k, n)
    except (TypeError, ValueError) as exc:
        return False, str(exc)
    return True, "ok"


def main():
    t0 = time.perf_counter()
    print("== 1. Rigorous bound on e and BCS prefactor 2*exp(gamma)/pi ==")
    e_lo, e_hi = prove_e_bracket()
    print(f"e in [{float(e_lo):.12f}, {float(e_hi):.12f}] (exact rationals) => 2.718 < e < 2.719 verified")
    gamma = 0.5772156649015328606
    pref = 2.0 * math.exp(gamma) / math.pi
    rel_err = (pref - 1.13) / 1.13
    print(f"2*exp(gamma)/pi = {pref:.16f}, vs 1.13: rel_diff = {rel_err:.16f} ({rel_err*100:.4f}%)")

    print("\n== 2. Worked positive examples ==")
    examples = [(400, 4), (400, 5), (250, 6), (1, 10), (65535, 10)]
    for theta, n in examples:
        lo, hi, num, d_lo, d_hi = tc_bracket_mk(theta, n)
        tc_val = 1130.0 * theta * math.exp(-n)
        assert lo * d_lo <= num and hi * d_hi >= num
        assert lo <= tc_val <= hi
        assert hi * 100 <= 113 * theta * 1000
        print(f"Theta_D={theta}, n={n} (lambda=1/{n}): Tc={tc_val:.4f} mK, "
              f"bracket=[{lo}, {hi}] mK, width={hi-lo} mK, inside=True")

    print("\n== 3. Exact u128 bounds and exhaustive algebraic check ==")
    max_raw_num = 1130 * 65535 * (1000 ** 10)
    max_ceil_num = max_raw_num + (2718 ** 10 - 1)
    max_den_lo = 2719 ** 10
    assert max_raw_num < 2**128 and max_ceil_num < 2**128 and max_den_lo < 2**128
    print(f"max_raw_num  = {max_raw_num} ({max_raw_num.bit_length()} bits)")
    print(f"max_ceil_num = {max_ceil_num} ({max_ceil_num.bit_length()} bits)")
    print(f"max_den_2719 = {max_den_lo} ({max_den_lo.bit_length()} bits)")

    # Exhaustive check across all 65535 * 7 = 458745 inputs using exact integer math
    p1000 = {n: 1000 ** n for n in range(4, 11)}
    d2719 = {n: 2719 ** n for n in range(4, 11)}
    d2718 = {n: 2718 ** n for n in range(4, 11)}
    # Check exact rational inequality:
    # floor(1130*theta*1000^n / 2719^n) <= 1130*theta/e^n <= ceil(1130*theta*1000^n / 2718^n)
    # AND P4: hi * 100 <= 113 * theta * 1000
    # AND monotonicity: lo(theta, n+1) <= lo(theta, n) for n=4..9
    count = 0
    max_width = 0
    for theta in range(1, 65536):
        prev_lo = None
        for n in range(4, 11):
            num = 1130 * theta * p1000[n]
            lo = num // d2719[n]
            hi = (num + d2718[n] - 1) // d2718[n]
            # P1, P2
            assert lo * d2719[n] <= num
            assert num <= hi * d2718[n]
            # P4 (Tc < 1.13 Theta_D)
            assert hi * 100 <= 113 * theta * 1000
            # P3 (monotone non-increasing in n)
            if prev_lo is not None:
                assert lo <= prev_lo
            prev_lo = lo
            if hi - lo > max_width:
                max_width = hi - lo
            count += 1
    # Exact rational implication: for every n=4..10, (2718/1000)^n < e_lo^n < e^n < e_hi^n < (2719/1000)^n
    for n in range(4, 11):
        assert Fraction(2718, 1000) ** n < e_lo ** n
        assert e_hi ** n < Fraction(2719, 1000) ** n
    print(f"exhaustive grid checked: {count} inputs, P1/P2/P3/P4 all passed, max_width={max_width} mK")

    # Negative control: swapping 2718 and 2719 fails to bracket true value
    lo_bad = (1130 * 400 * 1000**4) // (2718**4)
    tc_400_4 = 1130.0 * 400 * math.exp(-4)
    assert lo_bad > tc_400_4
    print(f"negative control (wrong base 2718 in floor): lo_bad={lo_bad} > Tc={tc_400_4:.4f} (caught)")

    print("\n== 4. Domain & Tc-criterion positive/negative controls ==")
    for th, n in [(1, 4), (400, 4), (65535, 10)]:
        ok, msg = accept_query(th, n, "thermodynamic")
        assert ok, (th, n, msg)
        print(f"ACCEPTED ({th}, {n}, thermodynamic)")
    for tag in ("resistive_onset", "resistive_midpoint", "zero_resistance"):
        ok, msg = accept_query(400, 4, tag)
        assert not ok
        print(f"REJECTED tag={tag}: {msg}")
    bad_pairs = [
        (True, 4), (400, False), (400.0, 4), (400, 4.5),
        (0, 4), (65536, 4), (400, 0), (400, 1), (400, 2), (400, 3), (400, 11),
    ]
    for th, n in bad_pairs:
        ok, msg = accept_query(th, n, "thermodynamic")
        assert not ok
        try:
            tc_bracket_mk(th, n)
            raise AssertionError(f"tc_bracket_mk accepted {(th, n)}")
        except (TypeError, ValueError):
            pass
        print(f"REJECTED ({th!r}, {n!r}): {msg}")

    print("\n== 5. Two-band constant-coupling lambda_max check ==")
    v1 = v2 = 0.01
    for v12 in (0.23, 0.43, 0.63, 0.83, 1.03, 0.5):
        lmax = 0.5 * (v1 + v2) + math.sqrt((0.5 * (v1 - v2)) ** 2 + v12 ** 2)
        print(f"V12={v12}: lambda_max={lmax:.4f}, exp(-1/lambda_max)={math.exp(-1.0/lmax):.4e}, "
              f"in_weak_domain={0.1 <= lmax <= 0.25}")

    print(f"elapsed={time.perf_counter() - t0:.2f}s")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
