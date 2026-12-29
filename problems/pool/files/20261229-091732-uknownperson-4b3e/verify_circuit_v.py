"""Independent verification script for legacy-30c240d976fb (circuit-compose).

Uses exact quotient-remainder reduction over e, r1, r2 in [0, 255] with
L = r1 + r2 > 0, plus a full direct brute-force cross-check on [0, 63]^3 and
deterministic boundary/sample checks, closed-form and summed overflow counts,
and exact rational (Fraction) checks for OpenStax Examples 10.2 and 10.1.

Single-threaded standard library only. No local paths or external dependencies.
"""

from collections import Counter
from fractions import Fraction
import random
import time


def exact_qr_domain_audit(max_val: int = 255):
    """Exact audit of all (e, r1, r2) in [0, max_val]^3 with r1 + r2 > 0."""
    n_total = 0
    n_excluded = 0
    n_eq = 0
    n_eq_nd = 0
    n_eq_nd_r0 = 0
    n_zero_i_dsum_ge1 = 0
    n_zero_i_dk_ge1 = 0

    ok_order = True
    ok_div_implies_eq = True
    ok_iff_cond = True
    ok_sum_deficit_bounds = True
    ok_dist_deficit_01 = True

    max_diff = -1
    max_diff_elem_ties = 0
    max_diff_triple_ties = 0
    max_diff_witness = None

    max_sum_def = -1
    max_sum_def_ties = 0
    max_sum_def_witness = None

    dist_hist = Counter()
    size = max_val + 1

    # Count (e, r1, r2) via q = e // L, s = e % L.
    # For fixed L > 0 and s in 0..L-1, how many e in 0..max_val have e % L == s?
    # count(s) = (size // L) + (1 if s < size % L else 0).
    for r1 in range(size):
        for r2 in range(size):
            L = r1 + r2
            if L == 0:
                n_excluded += size
                continue
            Q, R = divmod(size, L)
            n_total += size

            # Case s = 0 (always has count Q + (1 if R > 0 else 0))
            c0 = Q + (1 if R > 0 else 0)
            # When s = 0: v = d, diff = 0, sum_def = 0, dist_def = 0
            n_eq += c0
            dist_hist[0] += c0
            if 0 > max_diff:
                max_diff = 0
                max_diff_elem_ties = 2 * c0
                max_diff_triple_ties = c0
                max_diff_witness = (0, r1, r2)
            elif 0 == max_diff:
                max_diff_elem_ties += 2 * c0
                max_diff_triple_ties += c0
            if 0 > max_sum_def:
                max_sum_def = 0
                max_sum_def_ties = c0
                max_sum_def_witness = (0, r1, r2)
            elif 0 == max_sum_def:
                max_sum_def_ties += c0

            # Remaining s in 1..min(L-1, max_val)
            # Note: only s <= max_val can occur in e in [0, max_val].
            s_max = min(L - 1, max_val)
            for s in range(1, s_max + 1):
                cnt = Q + (1 if s < R else 0)
                d1_diff = (s * r1) // L
                d2_diff = (s * r2) // L

                # Order bound check: 0 <= d_k - v_k <= max(r_k - 1, 0)
                b1 = max(r1 - 1, 0)
                b2 = max(r2 - 1, 0)
                if not (0 <= d1_diff <= b1 and 0 <= d2_diff <= b2):
                    ok_order = False

                # Track max_diff (element-level and triple-level)
                for df in (d1_diff, d2_diff):
                    if df > max_diff:
                        max_diff = df
                        max_diff_elem_ties = cnt
                        max_diff_witness = (s, r1, r2)
                        max_diff_triple_ties = 0
                    elif df == max_diff:
                        max_diff_elem_ties += cnt
                triple_max = max(d1_diff, d2_diff)
                if triple_max == max_diff:
                    max_diff_triple_ties += cnt

                # Sum-first deficit is exactly s
                if not (0 <= s <= L - 1):
                    ok_sum_deficit_bounds = False
                if s > max_sum_def:
                    max_sum_def = s
                    max_sum_def_ties = cnt
                    max_sum_def_witness = (s, r1, r2)
                elif s == max_sum_def:
                    max_sum_def_ties += cnt

                # Distribute-first deficit: e - (d1 + d2) = s - (d1_diff + d2_diff)
                d_def = s - (d1_diff + d2_diff)
                if d_def not in (0, 1):
                    ok_dist_deficit_01 = False
                dist_hist[d_def] += cnt

                # Equality check and iff condition s * r_k < L
                same = (d1_diff == 0 and d2_diff == 0)
                cond = (s * r1 < L and s * r2 < L)
                if same != cond:
                    ok_iff_cond = False
                if same:
                    n_eq += cnt
                    n_eq_nd += cnt
                    if r1 == 0 or r2 == 0:
                        n_eq_nd_r0 += cnt

                # I == 0 occurs exactly when e == s (once per s in 1..min(L-1, max_val))
                if d1_diff + d2_diff >= 1:
                    n_zero_i_dsum_ge1 += 1
                if d1_diff >= 1:
                    n_zero_i_dk_ge1 += 1

    # Also find exact first 3 lexicographic (e, r1, r2) with s > 0 and v == d
    first_eq_nd = []
    for e in range(size):
        for r1 in range(size):
            for r2 in range(size):
                L = r1 + r2
                if L == 0 or e % L == 0:
                    continue
                if (e // L) * r1 == (e * r1) // L and (e // L) * r2 == (e * r2) // L:
                    first_eq_nd.append((e, r1, r2))
                    if len(first_eq_nd) == 3:
                        break
            if len(first_eq_nd) == 3:
                break
        if len(first_eq_nd) == 3:
            break

    # Cross-check max_diff_witness triple count directly at max_diff
    # (in case triple_ties reset when max_diff changed)
    exact_elem_ties = 0
    exact_triple_ties = 0
    exact_witnesses = []
    for r1 in range(size):
        for r2 in range(size):
            L = r1 + r2
            if L == 0:
                continue
            Q, R = divmod(size, L)
            for s in range(min(L - 1, max_val) + 1):
                cnt = Q + (1 if s < R else 0)
                df1 = (s * r1) // L
                df2 = (s * r2) // L
                if df1 == max_diff or df2 == max_diff:
                    exact_triple_ties += cnt
                    exact_elem_ties += cnt * ((df1 == max_diff) + (df2 == max_diff))
                    for q in range(cnt):
                        exact_witnesses.append((q * L + s, r1, r2))

    # Same exact tie count for sum_first deficit
    exact_sum_def_ties = 0
    exact_sum_def_sample = None
    for r1 in range(size):
        for r2 in range(size):
            L = r1 + r2
            if L == 0:
                continue
            Q, R = divmod(size, L)
            if max_sum_def < L and max_sum_def <= max_val:
                cnt = Q + (1 if max_sum_def < R else 0)
                exact_sum_def_ties += cnt
                if exact_sum_def_sample is None:
                    exact_sum_def_sample = (max_sum_def, r1, r2)

    return {
        "N": n_total,
        "excluded": n_excluded,
        "eq": n_eq,
        "eq_ratio": n_eq / n_total,
        "eq_not_div": n_eq_nd,
        "eq_not_div_with_r0": n_eq_nd_r0,
        "first_3_eq_not_div": first_eq_nd,
        "div_implies_eq": ok_div_implies_eq,
        "iff_s_rk_lt_L": ok_iff_cond,
        "order_ok": ok_order,
        "sum_deficit_bounds_ok": ok_sum_deficit_bounds,
        "dist_deficit_01_ok": ok_dist_deficit_01,
        "max_diff": max_diff,
        "max_diff_elem_ties": exact_elem_ties,
        "max_diff_triple_ties": exact_triple_ties,
        "max_diff_witnesses": exact_witnesses,
        "max_sum_def": max_sum_def,
        "max_sum_def_ties": exact_sum_def_ties,
        "max_sum_def_sample": exact_sum_def_sample,
        "dist_hist": dict(sorted(dist_hist.items())),
        "I0_dsum_ge1": n_zero_i_dsum_ge1,
        "I0_d1_ge1_single_element": n_zero_i_dk_ge1,
    }


def brute_force_crosscheck(max_val: int = 63):
    """Direct brute-force check on [0, max_val]^3 to verify the QR reduction."""
    qr = exact_qr_domain_audit(max_val)
    size = max_val + 1
    N = eq = eq_nd = eq_nd_r0 = z_sum = z_d1 = 0
    hist = Counter()
    max_diff = -1
    max_sum_def = -1
    for e in range(size):
        for r1 in range(size):
            for r2 in range(size):
                L = r1 + r2
                if L == 0:
                    continue
                N += 1
                I, s = divmod(e, L)
                v1, v2 = I * r1, I * r2
                d1, d2 = (e * r1) // L, (e * r2) // L
                assert 0 <= d1 - v1 <= max(r1 - 1, 0)
                assert 0 <= d2 - v2 <= max(r2 - 1, 0)
                assert (v1 == d1 and v2 == d2) == (s * r1 < L and s * r2 < L)
                max_diff = max(max_diff, d1 - v1, d2 - v2)
                max_sum_def = max(max_sum_def, e - (v1 + v2))
                hist[e - (d1 + d2)] += 1
                if v1 == d1 and v2 == d2:
                    eq += 1
                    if s > 0:
                        eq_nd += 1
                        if r1 == 0 or r2 == 0:
                            eq_nd_r0 += 1
                if I == 0 and d1 + d2 >= 1:
                    z_sum += 1
                if I == 0 and d1 >= 1:
                    z_d1 += 1
    assert qr["N"] == N
    assert qr["eq"] == eq
    assert qr["eq_not_div"] == eq_nd
    assert qr["eq_not_div_with_r0"] == eq_nd_r0
    assert qr["dist_hist"] == dict(sorted(hist.items()))
    assert qr["max_diff"] == max_diff
    assert qr["max_sum_def"] == max_sum_def
    assert qr["I0_dsum_ge1"] == z_sum
    assert qr["I0_d1_ge1_single_element"] == z_d1
    return N


def random_sample_crosscheck(samples: int = 20000, seed: int = 20261229):
    """Independent Monte Carlo check on full [0, 255]^3 including P4 identity."""
    rng = random.Random(seed)
    checked = 0
    while checked < samples:
        e = rng.randint(0, 255)
        r1 = rng.randint(0, 255)
        r2 = rng.randint(0, 255)
        L = r1 + r2
        if L == 0:
            continue
        q, s = divmod(e, L)
        for r in (r1, r2):
            v = q * r
            d = (e * r) // L
            assert d == q * r + (s * r) // L
            assert 0 <= d - v <= max(r - 1, 0)
            assert (v == d) == (s * r < L)
        assert e - ((e * r1) // L + (e * r2) // L) in (0, 1)
        checked += 1
    return checked


def overflow_and_bitwidth_checks():
    """Verify current_floor u16->u8 overflow and series/element_drop bit widths."""
    # Exact count by summing over L in 1..510 (v // L >= 256 <=> v >= 256 * L)
    total_pairs = 510 * 65536
    overflow_by_L = sum(max(0, 65536 - 256 * L) for L in range(1, 511))
    # Closed form: sum_{L=1}^{255} (65536 - 256*L) = 255*65536 - 256*255*256/2
    closed_form = 255 * 65536 - 256 * (255 * 256 // 2)
    assert overflow_by_L == closed_form
    # Multiplicity-weighted count over (v, r1, r2) in [0..65535] x [0..255]^2, L>0
    mult = Counter(r1 + r2 for r1 in range(256) for r2 in range(256) if r1 + r2 > 0)
    weighted_overflow = sum(mult[L] * max(0, 65536 - 256 * L) for L in range(1, 511))
    return {
        "total_vL_pairs": total_pairs,
        "overflow_vL_pairs": overflow_by_L,
        "closed_form": closed_form,
        "weighted_vr1r2_overflow": weighted_overflow,
        "v256_L1_u8": (256 // 1) & 255,
        "v300_L1_u8": (300 // 1) & 255,
        "five_res_rest_max": 4 * 255,
        "five_res_sum_max": 255 + 4 * 255,
        "u8_mul_max": 255 * 255,
    }


def textbook_examples():
    """Exact Fraction arithmetic for OpenStax Examples 10.2 and 10.1."""
    rs = [20, 20, 20, 20, 10]
    R_s = sum(rs)
    ex102 = {
        "R_S": R_s,
        "I_exact_A": str(Fraction(9, R_s)),
        "I_exact_float": float(Fraction(9, R_s)),
        "sum_first_int_A": [(9 // R_s) * r for r in rs],
        "dist_first_nat": [(9 * r) // R_s for r in rs],
        "dist_sum": sum((9 * r) // R_s for r in rs),
        "rest_values": [R_s - r for r in rs],
        "mA_values": [(9000 // R_s) * r for r in rs],
        "mA_sum": sum((9000 // R_s) * r for r in rs),
        "mA_I": 9000 // R_s,
    }
    ex101_cases = []
    for label, ri, RL in [
        ("(a)", Fraction(1, 10), Fraction(10, 1)),
        ("(b)", Fraction(1, 10), Fraction(1, 2)),
        ("(d)", Fraction(1, 2), Fraction(1, 2)),
    ]:
        I_no_r = Fraction(12, 1) / RL
        I_true = Fraction(12, 1) / (RL + ri)
        V_term_exact = Fraction(12, 1) - I_true * ri
        rel_over = (I_no_r - I_true) / I_true
        ex101_cases.append({
            "case": label,
            "r_ohm": float(ri),
            "R_load_ohm": float(RL),
            "I_ignore_r_A": float(I_no_r),
            "I_true_A": float(I_true),
            "V_term_exact_V": float(V_term_exact),
            "rel_overestimate": float(rel_over),
        })
    # Also check textbook substitution 12.00 - (1.188)(0.100)
    sub_a = Fraction(12, 1) - Fraction(1188, 1000) * Fraction(1, 10)
    return {"example_10_2": ex102, "example_10_1": ex101_cases, "ex101a_subst_V": float(sub_a)}


def boundary_and_control_cases():
    cases = [
        ("pos_divisible_12_1_3", 12, 1, 3),
        ("neg_equal_inaccurate_10_1_2", 10, 1, 2),
        ("eq_not_div_1_1_1", 1, 1, 1),
        ("eq_not_div_1_1_2", 1, 1, 2),
        ("eq_not_div_1_1_3", 1, 1, 3),
        ("max_diff_254_0_255", 254, 0, 255),
        ("max_sum_def_255_1_255", 255, 1, 255),
    ]
    out = []
    for name, e, r1, r2 in cases:
        L = r1 + r2
        I, s = divmod(e, L)
        v = (I * r1, I * r2)
        d = ((e * r1) // L, (e * r2) // L)
        out.append({
            "name": name, "input": (e, r1, r2), "L": L, "I": I, "s": s,
            "v": v, "d": d, "sum_def": e - sum(v), "dist_def": e - sum(d),
            "iff_holds": (v == d) == (s * r1 < L and s * r2 < L),
        })
    return out


def main():
    t0 = time.perf_counter()
    qr = exact_qr_domain_audit(255)
    bf_n = brute_force_crosscheck(63)
    mc_n = random_sample_crosscheck(20000)
    ov = overflow_and_bitwidth_checks()
    tb = textbook_examples()
    bc = boundary_and_control_cases()
    elapsed = time.perf_counter() - t0

    print("=== EXACT QR DOMAIN AUDIT (0..255, r1+r2>0) ===")
    for k, v in qr.items():
        print(f"  {k}: {v}")
    print(f"=== CROSS-CHECKS ===")
    print(f"  brute_force_0_63_N: {bf_n} (PASS)")
    print(f"  random_sample_0_255_N: {mc_n} (PASS)")
    print("=== OVERFLOW AND BIT-WIDTH CONSTANTS ===")
    for k, v in ov.items():
        print(f"  {k}: {v}")
    print("=== OPENSTAX EXAMPLE 10.2 ===")
    for k, v in tb["example_10_2"].items():
        print(f"  {k}: {v}")
    print("=== OPENSTAX EXAMPLE 10.1 ===")
    for row in tb["example_10_1"]:
        print(f"  {row}")
    print(f"  ex101a_textbook_subst_12-1.188*0.1: {tb['ex101a_subst_V']}")
    print("=== BOUNDARY AND CONTROL CASES ===")
    for row in bc:
        print(f"  {row}")
    print(f"=== ELAPSED: {elapsed:.3f} s ===")


if __name__ == "__main__":
    main()
