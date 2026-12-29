#!/usr/bin/env python3
"""Independent verification of legacy-277711e6b5e0 (collinear velocity composition
and u8 fixed-point rounding counterexamples).

Pure Python standard library (fractions, math), single-threaded, zero local paths.
Checks all 65,536 (x, y) in [0, 255]^2 exhaustively, plus exact rational proofs
and algebraic identities.
"""

from fractions import Fraction as F


def einstein_collinear(a, b):
    return (a + b) / (1 + a * b)


def main():
    print("=== 1. COUNTEREXAMPLE A: STRICT UPPER BOUND (LEXICOGRAPHIC MIN) ===")
    # Search 0 < p/q < 1, 0 < r/s < 1 with q, s in {1,2,3,4}
    # Note: the original draft iterates unreduced (p, q), (r, s); check BOTH unreduced & reduced!
    candidates_unred = []
    candidates_red = []
    for q in range(1, 5):
        for s in range(1, 5):
            for p in range(1, q):
                for r in range(1, s):
                    a, b = F(p, q), F(r, s)
                    if a + b >= 1:
                        key = (max(q, s), q + s, p + r)
                        candidates_unred.append((key, a, b, a + b, einstein_collinear(a, b)))
                        if a.denominator == q and b.denominator == s:
                            candidates_red.append((key, a, b, a + b, einstein_collinear(a, b)))
    min_unred = min(candidates_unred, key=lambda t: t[0])
    min_red = min(candidates_red, key=lambda t: t[0])
    print(f"  Min (unreduced loop): key={min_unred[0]}, a={min_unred[1]}, b={min_unred[2]}, a+b={min_unred[3]}, comp={min_unred[4]}")
    print(f"  Min (reduced loop):   key={min_red[0]}, a={min_red[1]}, b={min_red[2]}, a+b={min_red[3]}, comp={min_red[4]}")
    print(f"  Control (1/3, 1/3): a+b={F(1,3)+F(1,3)}, comp={einstein_collinear(F(1,3), F(1,3))}")
    print(f"  Control (3/5, 3/5): a+b={F(3,5)+F(3,5)}, comp={einstein_collinear(F(3,5), F(3,5))}")

    print("\n=== 2. COUNTEREXAMPLE B: SIGNED / |a|=1 DENOMINATOR CHECK ===")
    for a, b in ((F(1), F(-1)), (F(2), F(-1, 2))):
        num = a + b
        den = 1 + a * b
        print(f"  (a={a}, b={b}): numerator={num}, denominator={den} (undefined={den == 0})")
    for a, b in ((F(1), F(1, 2)), (F(-1), F(1, 2))):
        print(f"  Boundary control (a={a}, b={b}): comp={einstein_collinear(a, b)}")
    # Algebraic proof: for -1 < a, b < 1, 1 + ab > 0 since |ab| < 1
    # Equivalently (1-a)(1-b) > 0 and (1+a)(1+b) > 0 -> 1 + ab > |a + b| >= 0
    all_dom_ok = True
    for q in (2, 3, 4, 5):
        for p in range(-q + 1, q):
            for r in range(-q + 1, q):
                a, b = F(p, q), F(r, q)
                c = einstein_collinear(a, b)
                if not (1 + a * b > 0 and -1 < c < 1):
                    all_dom_ok = False
    print(f"  Signed grid check (-1 < a,b < 1, den<=5): all 1+ab>0 and -1<U/c<1: {all_dom_ok}")

    print("\n=== 3. COUNTEREXAMPLE C: u8 FIXED-POINT (UNIT = c/256), ALL 65,536 PAIRS ===")
    total_pairs = 256 * 256
    round_ge_256 = []
    round_gt_256 = 0
    trunc_zero_nonzero_in = 0
    floor_ge_256 = 0
    floor_qspec_ok = True
    max_n = 0
    max_d = 0
    max_r1d = 0
    max_2n_plus_d = 0
    u8_sum_wrap = 0

    for x in range(256):
        for y in range(256):
            n = 65536 * (x + y)
            d = 65536 + x * y
            if x + y > 255:
                u8_sum_wrap += 1
            if n > max_n:
                max_n = n
            if d > max_d:
                max_d = d
            if 2 * n + d > max_2n_plus_d:
                max_2n_plus_d = 2 * n + d

            q_round = (2 * n + d) // (2 * d)
            q_floor = n // d
            if q_round >= 256:
                round_ge_256.append((x, y, q_round))
                if q_round > 256:
                    round_gt_256 += 1
            if (q_round & 0xFF) == 0 and (x, y) != (0, 0):
                trunc_zero_nonzero_in += 1
            if q_floor >= 256:
                floor_ge_256 += 1
            if not (q_floor * d <= n < (q_floor + 1) * d):
                floor_qspec_ok = False
            r1d = (q_floor + 1) * d
            if r1d > max_r1d:
                max_r1d = r1d

    # Check u32 safety for round_impl's intermediate (2*n + d) and (2*d)
    u32_max = (1 << 32) - 1
    min_sum = min(x + y for x, y, _ in round_ge_256)
    min_sum_pairs = [(x, y) for x, y, _ in round_ge_256 if x + y == min_sum]
    min_diag = min(x for x, y, _ in round_ge_256 if x == y)
    # Check algebraic equivalence: 65536(x+y) < 256(65536+xy) <=> (256-x)(256-y) > 0
    equiv_ok = all((65536 * (x + y) < 256 * (65536 + x * y)) == ((256 - x) * (256 - y) > 0) for x in (0, 86, 241, 255) for y in (0, 86, 241, 255))

    print(f"  Total pairs: {total_pairs}")
    print(f"  round_impl >= 256: count={len(round_ge_256)}, strictly >256: {round_gt_256}")
    print(f"  round_impl truncated mod 256 == 0 (excluding (0,0)): {trunc_zero_nonzero_in}")
    print(f"  Min (x+y) trigger sum={min_sum}, pairs={min_sum_pairs}")
    print(f"  Min diagonal trigger x=y={min_diag}")

    # Witness (86, 255) and neighbors (85, 255), (86, 254)
    for x, y in ((86, 255), (85, 255), (86, 254), (241, 241), (255, 255)):
        n = 65536 * (x + y)
        d = 65536 + x * y
        ex = F(n, d)
        qr = (2 * n + d) // (2 * d)
        qf = n // d
        print(f"  Witness ({x},{y}): exact={ex} (~{float(ex):.14f}), round={qr}, round%256={qr%256}, floor={qf}")

    # Verify contract rejection of round_impl truncated at (86, 255)
    nx, dx = 65536 * (86 + 255), 65536 + 86 * 255
    rej_0 = (0 * dx <= nx < 1 * dx)
    print(f"  Contract rejects truncated 0 at (86,255): 0*d<=n<d is {rej_0}")
    print(f"  floor_impl >= 256: {floor_ge_256}, floor_qspec_all_65536: {floor_qspec_ok}")
    print(f"  Algebraic identity (256-x)(256-y)>0: {equiv_ok}")
    print(f"  max_n={max_n}, max_d={max_d}, max_(floor+1)*d={max_r1d}, max_(2n+d)={max_2n_plus_d}, u32_max={u32_max} (fits u32: {max_r1d <= u32_max and max_2n_plus_d <= u32_max})")
    print(f"  max_n > 2^16-1: {max_n > 65535}, max_r1d > 2^16-1: {max_r1d > 65535}")
    print(f"  u8 sum wrap (x+y > 255): {u8_sum_wrap}")
    print("\nALL INDEPENDENT CHECKS COMPLETE")


if __name__ == "__main__":
    main()
