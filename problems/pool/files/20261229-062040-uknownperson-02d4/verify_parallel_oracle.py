"""Independent pure-stdlib exhaustive Fraction oracle for legacy-f8f73423ead5.

Verifies the exact rational parallel-resistor / series-spring harmonic-sum model
(OpenStax University Physics Vol. 2, 2016, §10.2 Eq. 10.3) without executing
any author scripts or requiring Rattle/Bazel:
1. All 65,536 (u8, u8) pairs: domain split, exactness, bounds, monotonicity, AM-HM,
   and semantic-mutant error counts.
2. All 4,096 positive 3-branch triples [1..16]^3: associativity & explicit formula.
3. Exact u16 voltage overflow count on positive u8^3 via O(256^2) arithmetic.
4. Featured #19/#20 benchmark values and divisors of 1000 in 1..255.
"""

from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def main():
    # 1. Exhaustive 65,536 (u8, u8) grid
    n_pos = 0
    n_single = 0
    n_double = 0
    n_exact_int = 0
    n_non_int = 0
    n_floor_zero = 0
    n_series_eq_par = 0
    n_trunc_err = 0
    n_series_err = 0
    max_unred = (0, 0, Fraction(-1))
    max_red = (0, 0, Fraction(-1))
    first_trunc_witness = None

    for r1 in range(256):
        for r2 in range(256):
            if r1 == 0 and r2 == 0:
                n_double += 1
                continue
            num = r1 * r2
            den = r1 + r2
            q = Fraction(num, den)

            if r1 == 0 or r2 == 0:
                n_single += 1
                check(q == 0, f"single short ({r1},{r2})")
                if den != 0:  # series_sum_confusion returns den != 0 on single short
                    n_series_err += 1
                continue

            n_pos += 1
            # Anti-cheating reciprocal law: 1/(1/r1 + 1/r2) == (r1*r2)/(r1+r2)
            harm = Fraction(1, Fraction(1, r1) + Fraction(1, r2))
            check(harm == q, f"harmonic eq mismatch ({r1},{r2})")
            # Commutativity
            check(Fraction(r2 * r1, r2 + r1) == q, f"comm ({r1},{r2})")
            # Strict monotonicity Rp < min(r1, r2)
            check(0 < q < min(r1, r2), f"monotonicity ({r1},{r2})")
            # AM-HM inequality 4*Rp <= r1 + r2 and strict Rp < r1 + r2
            check(4 * q <= r1 + r2 and q < r1 + r2, f"AM-HM ({r1},{r2})")
            if q == r1 + r2:
                n_series_eq_par += 1
            if den != q:
                n_series_err += 1

            # Exactness & floor-division mutant
            if q.denominator == 1:
                n_exact_int += 1
            else:
                n_non_int += 1
                n_trunc_err += 1
                if first_trunc_witness is None:
                    first_trunc_witness = (r1, r2, num // den, q)
                if num // den == 0:
                    n_floor_zero += 1

            if (num, den) > (max_unred[0], max_unred[1]):
                max_unred = (num, den, q)
            if (q.numerator, q.denominator) > (max_red[0], max_red[1]):
                max_red = (q.numerator, q.denominator, q)

    check(n_pos == 65025 and n_single == 510 and n_double == 1, "domain partition")
    check(n_pos + n_single + n_double == 65536, "total 65,536")
    check(n_exact_int == 531 and n_non_int == 64494 and n_floor_zero == 509, "integer/non-integer/floor-zero")
    check(n_series_eq_par == 0 and n_series_err == 65535 and n_trunc_err == 64494, "mutant error counts")
    check(first_trunc_witness == (1, 1, 0, Fraction(1, 2)), "first truncate witness (1,1)->0/1 != 1/2")
    check(max_unred[:2] == (65025, 510) and max_red[:2] == (64770, 509), "max unreduced/reduced")
    print(
        f"[CHECK 1] 65,536 grid: pos={n_pos}, single_short={n_single}, double_short={n_double}; "
        f"exact_int={n_exact_int}, non_int={n_non_int}, floor_zero={n_floor_zero}; "
        f"max_unred={max_unred[0]}/{max_unred[1]}, max_red={max_red[0]}/{max_red[1]}; "
        f"series==par: {n_series_eq_par}, series_err={n_series_err}, trunc_err={n_trunc_err}, first_trunc={first_trunc_witness[:2]}"
    )

    # 2. All 4,096 positive 3-branch triples [1..16]^3
    n_triples = 0
    for a in range(1, 17):
        for b in range(1, 17):
            p_ab = Fraction(a * b, a + b)
            for c in range(1, 17):
                lhs = Fraction(1, Fraction(1, p_ab) + Fraction(1, c))
                p_bc = Fraction(b * c, b + c)
                rhs = Fraction(1, Fraction(1, a) + Fraction(1, p_bc))
                explicit = Fraction(a * b * c, a * b + b * c + c * a)
                check(lhs == rhs == explicit, f"3-branch ({a},{b},{c})")
                n_triples += 1
    check(n_triples == 4096, "4,096 triples")
    print(f"[CHECK 2] 3-branch associativity & explicit formula verified on {n_triples} triples [1..16]^3")

    # 3. Exact u16/u32 bounds & u16 voltage overflow count on positive (I, r1, r2) in u8^3
    check(255 * 255 == 65025 <= 65535, "parallel_num u16 bound")
    check(255 + 255 == 510 <= 65535, "parallel_den u16 bound")
    max_v_num = 255 ** 3
    check(max_v_num == 16581375 < (1 << 24) < (1 << 32), "voltage_num u32 bound")

    overflow_triples = 0
    first_ov = None
    for r1 in range(1, 256):
        for r2 in range(1, 256):
            prod = r1 * r2
            max_ok_i = 65535 // prod
            if max_ok_i < 255:
                overflow_triples += 255 - max_ok_i
    # Find lexicographically smallest (I, r1, r2) with I*r1*r2 >= 65536
    for cur in range(1, 256):
        if first_ov is not None:
            break
        for r1 in range(1, 256):
            prod_cr1 = cur * r1
            min_r2 = (65535 // prod_cr1) + 1
            if min_r2 <= 255:
                first_ov = (cur, r1, min_r2, prod_cr1 * min_r2)
                break
    check(overflow_triples == 15243854, f"overflow triples={overflow_triples}")
    check(first_ov == (2, 129, 255, 65790), f"first overflow={first_ov}")
    print(
        f"[CHECK 3] u16 overflow triples (positive r1,r2): {overflow_triples}; "
        f"first={first_ov[:3]} -> {first_ov[3]}; max u32 num={max_v_num} < 2^24 < 2^32"
    )

    # 4. Featured #19/#20 benchmarks & divisors of 1000 in 1..255
    check(Fraction(3 * 6, 3 + 6) == 2 and Fraction(3 * 3 * 6, 3 + 6) == 6, "3||6=2, 3A->6V")
    check(Fraction(1 * 255, 1 + 255) == Fraction(255, 256) > 0, "1||255=255/256")
    check(Fraction(1 * 2 * 2, 1 * 2 + 2 * 2 + 2 * 1) == Fraction(1, 2), "OpenStax Ex 10.3: 1||2||2=1/2")
    check(Fraction(100 * 250, 100 + 250) == Fraction(500, 7), "springs 100||250=500/7")
    check(Fraction(1, 100) + Fraction(1, 250) == Fraction(7, 500), "compliance 7/500 m/N = 14 mm/N")
    check(Fraction(200 * 500, 200 + 500) == Fraction(1000, 7), "springs 200||500=1000/7")
    check(all(Fraction(1, 2) != n for n in range(100)), "1/2 != nat n witness")
    divs_1000 = [d for d in range(1, 256) if 1000 % d == 0]
    u8_comp = [d for d in divs_1000 if 1000 // d <= 255]
    check(len(divs_1000) == 14 and len(u8_comp) == 12, f"divs={len(divs_1000)}, u8_comp={len(u8_comp)}")
    print(
        f"[CHECK 4] Benchmarks OK (3||6=2, 3A->6V, 1||255=255/256, 1||2||2=1/2, 100||250=500/7, "
        f"c=7/500=14 mm/N, 200||500=1000/7); divisors(1000) in 1..255: {len(divs_1000)} ({divs_1000}), u8-admissible: {len(u8_comp)}"
    )
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
