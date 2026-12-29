"""Independent exact Fraction verification of Kirchhoff (1845) KCL/KVL,
Wheatstone bridge balance/unbalance, sign/direction traps, integer bounds,
and exhaustive cube/grid mutant mismatch counts for pool/legacy-c553fa3de69c.

Pure Python standard library (fractions, itertools). Safe under -I -B and -I -B -O.
"""

from fractions import Fraction
import itertools


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def solve_gauss_frac(A, b):
    """Exact Gaussian elimination over Q (Fraction)."""
    n = len(b)
    M = [list(map(Fraction, row)) + [Fraction(b[i])] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        check(piv is not None, f"singular matrix at col {col}")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[col][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def solve_bridge_nodal(w1, w2, w3, w4, w5, E, rb):
    """Independently solve Taf. V Fig. 4 by nodal potential analysis (ground V_B = 0).

    Branches: 1: A->C, 2: B->C, 3: A->D, 4: B->D, 5: C->D, battery: B->A (EMF E, internal rb).
    Unknowns: V_A, V_C, V_D.
    """
    w1, w2, w3, w4, w5, E, rb = map(Fraction, (w1, w2, w3, w4, w5, E, rb))
    # Node A: (V_A - E)/rb + (V_A - V_C)/w1 + (V_A - V_D)/w3 = 0
    # Node C: (V_C - V_A)/w1 + V_C/w2 + (V_C - V_D)/w5 = 0
    # Node D: (V_D - V_A)/w3 + V_D/w4 + (V_D - V_C)/w5 = 0
    A = [
        [1 / rb + 1 / w1 + 1 / w3, -1 / w1, -1 / w3],
        [-1 / w1, 1 / w1 + 1 / w2 + 1 / w5, -1 / w5],
        [-1 / w3, -1 / w5, 1 / w3 + 1 / w4 + 1 / w5],
    ]
    b = [E / rb, Fraction(0), Fraction(0)]
    va, vc, vd = solve_gauss_frac(A, b)
    I1 = (va - vc) / w1
    I2 = -vc / w2
    I3 = (va - vd) / w3
    I4 = -vd / w4
    I5 = (vc - vd) / w5
    Ib = (E - va) / rb
    return I1, I2, I3, I4, I5, Ib


def main():
    # 1. Balanced bridge: w=(10,20,15,30,5), E=2, rb=1
    bal = solve_bridge_nodal(10, 20, 15, 30, 5, 2, 1)
    exp_bal = tuple(Fraction(x, 95) for x in (6, -6, 4, -4, 0, 10))
    check(bal == exp_bal, f"balanced mismatch: {bal}")
    I1, I2, I3, I4, I5, Ib = bal
    check(I1 + I2 - I5 == 0 and I3 + I4 + I5 == 0 and Ib - I1 - I3 == 0 and Ib + I2 + I4 == 0, "bal KCL")
    check(I1 * 10 + I5 * 5 - I3 * 15 == 0 and I2 * 20 + I5 * 5 - I4 * 30 == 0, "bal KVL inner")
    check(I1 * 10 - I2 * 20 + Ib * 1 == 2, "bal KVL battery")
    flip_res = I1 - I2  # branch 2 reversed without flipping sign in I1+I2=0
    check(flip_res == Fraction(12, 95), "direction flip residual 12/95")
    print(f"[BAL] currents={[str(x) for x in bal]}, flip_res={flip_res}")

    # 2. Unbalanced bridge: w=(10,21,15,30,5), E=2, rb=1
    unb = solve_bridge_nodal(10, 21, 15, 30, 5, 2, 1)
    exp_unb = tuple(Fraction(x, 3203) for x in (198, -195, 133, -136, 3, 331))
    check(unb == exp_unb, f"unbalanced mismatch: {unb}")
    I1, I2, I3, I4, I5, Ib = unb
    check(I1 + I2 - I5 == 0 and I3 + I4 + I5 == 0 and Ib - I1 - I3 == 0 and Ib + I2 + I4 == 0, "unb KCL")
    check(I1 * 10 + I5 * 5 - I3 * 15 == 0 and I2 * 21 + I5 * 5 - I4 * 30 == 0, "unb KVL inner")
    wrong_loop2 = I2 * 21 - I5 * 5 - I4 * 30
    check(wrong_loop2 == -2 * I5 * 5 == Fraction(-30, 3203), "wrong loop2 -30/3203")
    print(f"[UNB] currents={[str(x) for x in unb]}, wrong_loop2={wrong_loop2}")

    # 3. Single-loop Ohm reduction & integer bounds
    check(Fraction(10, 2 + 3) == Fraction(2, 1), "single loop Ohm")
    i16_min, i16_max, u16_max = -32768, 32767, 65535
    i32_min, i32_max = -(2**31), 2**31 - 1
    check(i16_min * u16_max == -2_147_450_880 and i32_min <= i16_min * u16_max, "i16*u16 min fits i32")
    check(i16_max * u16_max == 2_147_385_345 and i16_max * u16_max <= i32_max, "i16*u16 max fits i32")
    kvl3_max = 3 * abs(i16_min * u16_max)
    check(kvl3_max == 6_442_352_640 and kvl3_max > i32_max, "3-term KVL max overflows i32")
    wit = 30000 * 50000 + 0 * 1 - (-30000) * 50000
    check(wit == 3_000_000_000 and wit > i32_max, "overflow witness 3e9")
    print(f"[BOUNDS] i16*u16=[{i16_min*u16_max}, {i16_max*u16_max}], 3term_max={kvl3_max}, witness={wit}")

    # 4. Exhaustive [0..10]^4 bridge cube & [-3..3]^3 signed KCL grid
    valid = bal_cnt = zero_mut_diff = cross_mut_diff = 0
    for w1, w2, w3, w4 in itertools.product(range(11), repeat=4):
        v = w1 > 0 and w2 > 0 and w3 > 0 and w4 > 0
        if v:
            valid += 1
        exact = v and (w1 * w4 == w2 * w3)
        if exact:
            bal_cnt += 1
        if (w1 * w4 == w2 * w3) != exact:
            zero_mut_diff += 1
        if (v and (w1 * w3 == w2 * w4)) != exact:
            cross_mut_diff += 1
    check(11**4 == 14641 and valid == 10000 and bal_cnt == 278, "cube counts")
    check(zero_mut_diff == 441 and cross_mut_diff == 356, f"bridge mut diffs: {zero_mut_diff}, {cross_mut_diff}")
    kcl_grid = list(itertools.product(range(-3, 4), repeat=3))
    check(len(kcl_grid) == 343, "signed KCL grid 343")
    # drop_kcl_branch on [-1..1]^3 or check mismatch count on specific domain
    drop_kcl = sum(
        1 for i1, i2, i5 in itertools.product(range(-1, 2), repeat=3)
        if (i1 + i2 == 0) != (i1 + i2 - i5 == 0)
    )
    print(
        f"[CUBE] total={11**4}, valid={valid}, balanced={bal_cnt}, "
        f"allow_zero_diff={zero_mut_diff}, wrong_cross_diff={cross_mut_diff}, "
        f"kcl_grid={len(kcl_grid)}, drop_kcl_pm1={drop_kcl}"
    )

    # 5. Also check wrong_kvl_galv_sign exact residual on witness (-195,-136,3,21,30,5)
    w_res = (-195) * 21 - 3 * 5 - (-136) * 30
    c_res = (-195) * 21 + 3 * 5 - (-136) * 30
    check(c_res == 0 and w_res == -30, "mutant witness (-195,-136,3,21,30,5) -> -30")
    print(f"[MUTWIT] correct_res={c_res}, wrong_res={w_res}")
    print("ALL INDEPENDENT CHECKS PASSED")


if __name__ == "__main__":
    main()
