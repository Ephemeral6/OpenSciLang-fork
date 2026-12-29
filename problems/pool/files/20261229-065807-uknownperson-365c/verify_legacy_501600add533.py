#!/usr/bin/env python3
"""Independent exact-Fraction verification script for OpenSciLang record legacy-501600add533
(Rattle/AnTT formalization of Einstein 1905/1920 §5 collinear velocity addition on u8 x u8 grid).

Uses Python standard library only (fractions.Fraction). Zero third-party imports.
"""

from fractions import Fraction


def main():
    GRID = 256
    BUDGET_DEN = 1000
    GRID_SQ = GRID * GRID  # 65536

    accepted_total = 0
    accepted_axes = 0
    accepted_interior = 0
    rejected_total = 0

    disc_rat_vs_nat = 0
    disc_nat_vs_diff = 0
    disc_nat_vs_crit = 0
    disc_ident = 0
    disc_sublum = 0
    disc_sym = 0

    max_u8_product = 0
    max_checked_u8_sum = 0
    max_interior_u8_sum = 0
    max_interior_witness = None
    u8_mul_overflow_pairs = 0
    first_overflow = None
    first_diag_overflow = None

    # Semantic mutant counters
    m_thr66_fp, m_thr66_fn, m_thr66_list = 0, 0, []
    m_orig_fp, m_orig_fn, m_orig_list = 0, 0, []
    m_sym_fp, m_sym_fn = 0, 0
    m_sym_first_fp, m_sym_first_fn = None, None
    m_wrap_fp = 0
    m_always_false_err = 0
    m_always_true_err = 0

    for p in range(GRID):
        a = Fraction(p, GRID)
        for q in range(GRID):
            b = Fraction(q, GRID)
            g = a + b
            e = (a + b) / (1 + a * b)

            # 1. Exact rational spec |G - E| <= E / 1000
            ok_rat = abs(g - e) <= e / BUDGET_DEN

            # 2. Algebraic identity G - E = E * a * b
            if (g - e) != e * a * b:
                disc_ident += 1

            # 3. Two-sided cleared-denominator N spec
            pq = p * q
            g_num = (p + q) * (GRID_SQ + pq)
            e_num = (p + q) * GRID_SQ
            ok_nat = (999 * e_num <= 1000 * g_num) and (1000 * g_num <= 1001 * e_num)

            # 4. Direct difference spec (safe since e_num <= g_num)
            ok_diff = (e_num <= g_num) and (1000 * (g_num - e_num) <= e_num)

            # 5. Derived integer criterion
            ok_crit = (p == 0) or (q == 0) or (pq <= 65)

            if ok_rat != ok_nat:
                disc_rat_vs_nat += 1
            if ok_nat != ok_diff:
                disc_nat_vs_diff += 1
            if ok_nat != ok_crit:
                disc_nat_vs_crit += 1

            # Subluminality 0 <= E < 1 and symmetry
            if not (0 <= e < 1):
                disc_sublum += 1
            ok_swap = (q == 0) or (p == 0) or (q * p <= 65)
            if ok_crit != ok_swap:
                disc_sym += 1

            if pq > max_u8_product:
                max_u8_product = pq
            if pq > 255:
                u8_mul_overflow_pairs += 1
                if first_overflow is None:
                    first_overflow = (p, q)
                if p == q and first_diag_overflow is None:
                    first_diag_overflow = (p, q)

            if ok_rat:
                accepted_total += 1
                if p == 0 or q == 0:
                    accepted_axes += 1
                else:
                    accepted_interior += 1
                    if p + q > max_interior_u8_sum:
                        max_interior_u8_sum = p + q
                        max_interior_witness = (p, q)
                if p + q > max_checked_u8_sum:
                    max_checked_u8_sum = p + q
                m_always_false_err += 1
            else:
                rejected_total += 1
                m_always_true_err += 1

            # Mutant 1: threshold_66
            mt1 = (p == 0) or (q == 0) or (pq <= 66)
            if mt1 and not ok_rat:
                m_thr66_fp += 1
                m_thr66_list.append((p, q))
            elif (not mt1) and ok_rat:
                m_thr66_fn += 1

            # Mutant 2: reject_origin
            mt2 = False if (p == 0 and q == 0) else ((p == 0) or (q == 0) or (pq <= 65))
            if mt2 and not ok_rat:
                m_orig_fp += 1
            elif (not mt2) and ok_rat:
                m_orig_fn += 1
                m_orig_list.append((p, q))

            # Mutant 3: break_symmetry (p*p <= 65 instead of p*q <= 65)
            mt3 = (p == 0) or (q == 0) or (p * p <= 65)
            if mt3 and not ok_rat:
                m_sym_fp += 1
                if m_sym_first_fp is None:
                    m_sym_first_fp = (p, q)
            elif (not mt3) and ok_rat:
                m_sym_fn += 1
                if m_sym_first_fn is None:
                    m_sym_first_fn = (p, q)

            # Mutant 4: narrow_u8_mul mod 256 wrapping FP
            mt4 = (p == 0) or (q == 0) or ((pq % 256) <= 65)
            if mt4 and not ok_rat:
                m_wrap_fp += 1

    print(f"Total pairs: {GRID_SQ}")
    print(f"accepted_total={accepted_total} (axes={accepted_axes}, interior={accepted_interior}), rejected_total={rejected_total}")
    print(f"Discrepancies: rat_vs_nat={disc_rat_vs_nat}, nat_vs_diff={disc_nat_vs_diff}, nat_vs_crit={disc_nat_vs_crit}, "
          f"ident={disc_ident}, sublum={disc_sublum}, sym={disc_sym}")
    print(f"Bounds: max_u8_product={max_u8_product} (<=65535), max_checked_u8_sum={max_checked_u8_sum}, "
          f"max_interior_u8_sum={max_interior_u8_sum} at {max_interior_witness}")
    print(f"u8_mul_overflow_pairs={u8_mul_overflow_pairs}, first={first_overflow}, first_diag={first_diag_overflow}")
    print(f"Boundary witnesses:")
    for (p, q) in [(0, 0), (5, 13), (1, 65), (6, 11), (1, 66), (192, 192)]:
        a, b = Fraction(p, GRID), Fraction(q, GRID)
        g = a + b
        e = (a + b) / (1 + a * b)
        ok = abs(g - e) <= e / BUDGET_DEN
        print(f"  ({p},{q}): pq={p*q}, G={float(g):.6f}, E={float(e):.6f}, ok={ok}, G>1={g>1}, E<1={e<1}")
    print(f"Mutants:")
    print(f"  threshold_66  : FP={m_thr66_fp}, FN={m_thr66_fn}, pairs={m_thr66_list}")
    print(f"  reject_origin : FP={m_orig_fp}, FN={m_orig_fn}, pairs={m_orig_list}")
    print(f"  break_symmetry: FP={m_sym_fp} (first {m_sym_first_fp}), FN={m_sym_fn} (first {m_sym_first_fn}), total={m_sym_fp+m_sym_fn}")
    print(f"  narrow_u8_mul : overflow_pairs={u8_mul_overflow_pairs}, wrapping_FP={m_wrap_fp}")
    print(f"Vacuity controls: always_false_err={m_always_false_err}, always_true_err={m_always_true_err}")
    print("DONE")


if __name__ == "__main__":
    main()
