"""Independent exact-rational and numerical verification for legacy-a3ac7fb28f0f.

Recomputes every quantitative claim, table, control, contact law, Legendre
duality check, rounding error, [1..30]^3 triple scan, and negative control in
legacy-a3ac7fb28f0f using Python's standard library only, without executing any
author-supplied code.
"""
from __future__ import annotations

from fractions import Fraction
import math
import random


def assert_eq(name: str, got, expected, checks: list[str]) -> None:
    if got != expected:
        raise AssertionError(f"{name}: got {got!r}, expected {expected!r}")
    checks.append(name)


def poly_int_01(coeffs: list[Fraction]) -> Fraction:
    return sum((c / (k + 1) for k, c in enumerate(coeffs)), Fraction(0))


def simpson(f, a: Fraction, b: Fraction, n: int = 8) -> Fraction:
    assert n % 2 == 0
    h = (b - a) / n
    total = f(a) + f(b)
    for i in range(1, n):
        total += (4 if i % 2 == 1 else 2) * f(a + i * h)
    return total * h / 3


def main() -> int:
    checks: list[str] = []

    # 0. Issue #19 baseline: k1 = 120 N/m, k2 = 360 N/m, F = 9 N
    k1, k2, F9 = Fraction(120), Fraction(360), Fraction(9)
    c1, c2 = 1 / k1, 1 / k2
    c_ser = c1 + c2
    k_ser = 1 / c_ser
    assert_eq("series_c1", c1, Fraction(1, 120), checks)
    assert_eq("series_c2", c2, Fraction(1, 360), checks)
    assert_eq("series_c_total", c_ser, Fraction(1, 90), checks)
    assert_eq("series_k_eq", k_ser, Fraction(90), checks)
    assert_eq("series_x1", F9 / k1, Fraction(3, 40), checks)
    assert_eq("series_x2", F9 / k2, Fraction(1, 40), checks)
    assert_eq("series_x_total", F9 / k1 + F9 / k2, Fraction(1, 10), checks)
    U1_s, U2_s = F9 * F9 / (2 * k1), F9 * F9 / (2 * k2)
    assert_eq("series_U1", U1_s, Fraction(27, 80), checks)
    assert_eq("series_U2", U2_s, Fraction(9, 80), checks)
    assert_eq("series_U_total", U1_s + U2_s, Fraction(9, 20), checks)

    k_par = k1 + k2
    x_par = F9 / k_par
    assert_eq("parallel_k_eq", k_par, Fraction(480), checks)
    assert_eq("parallel_x_9N", x_par, Fraction(3, 160), checks)
    assert_eq("series_over_parallel_x_ratio", (F9 / k_ser) / x_par, Fraction(16, 3), checks)
    assert_eq("parallel_F1", k1 * x_par, Fraction(9, 4), checks)
    assert_eq("parallel_F2", k2 * x_par, Fraction(27, 4), checks)
    assert_eq("parallel_U_total", Fraction(1, 2) * k_par * x_par * x_par, Fraction(27, 320), checks)

    # 1. Self-weight vertical series pair
    def eval_stack(k_top: Fraction, w_top: Fraction, k_bot: Fraction, w_bot: Fraction, F: Fraction):
        x_top = (F + w_bot + w_top / 2) / k_top
        x_bot = (F + w_bot / 2) / k_bot

        def E_exact(k, w, x):
            a = x - w / (2 * k)
            b = w / k
            return (k / 2) * poly_int_01([a * a, 2 * a * b, b * b])

        def G_exact(k, w, x):
            a = x - w / (2 * k)
            b = w / k
            return -w * poly_int_01([Fraction(0), a, b])

        E_top = E_exact(k_top, w_top, x_top)
        E_bot = E_exact(k_bot, w_bot, x_bot)
        G_top = G_exact(k_top, w_top, x_top)
        G_bot = G_exact(k_bot, w_bot, x_bot)

        # Cross-check against tension-profile integral T(u)^2 / (2k) via Simpson's rule
        E_top_T = simpson(lambda u: (F + w_bot + w_top * u) ** 2 / (2 * k_top), Fraction(0), Fraction(1), n=8)
        E_bot_T = simpson(lambda u: (F + w_bot * u) ** 2 / (2 * k_bot), Fraction(0), Fraction(1), n=8)
        assert E_top_T == E_top and E_bot_T == E_bot

        U_el = E_top + E_bot
        U_spring_g = G_top + G_bot - w_bot * x_top
        U_end = -F * (x_top + x_bot)
        Pi = U_el + U_spring_g + U_end

        # Verify equilibrium by centered differences of Pi (exact for quadratics)
        h = Fraction(1, 1000)

        def pi_fn(xa, xb):
            return (
                E_exact(k_top, w_top, xa)
                + E_exact(k_bot, w_bot, xb)
                + G_exact(k_top, w_top, xa)
                + G_exact(k_bot, w_bot, xb)
                - w_bot * xa
                - F * (xa + xb)
            )

        assert (pi_fn(x_top + h, x_bot) - pi_fn(x_top - h, x_bot)) / (2 * h) == 0
        assert (pi_fn(x_top, x_bot + h) - pi_fn(x_top, x_bot - h)) / (2 * h) == 0

        # Negative control: zero-mean perturbation p(u) = u - 1/2 strictly raises E + G
        eps = Fraction(1, 10)
        dEG = simpson(
            lambda u: (k_top / 2) * (x_top + (w_top / k_top + eps) * (u - Fraction(1, 2))) ** 2
            - w_top * u * (x_top + (w_top / k_top + eps) * (u - Fraction(1, 2))),
            Fraction(0),
            Fraction(1),
            n=8,
        ) - (E_top + G_top)
        assert dEG == (k_top / 2) * eps * eps * Fraction(1, 12) and dEG > 0

        return {
            "xa": x_top,
            "xb": x_bot,
            "X": x_top + x_bot,
            "U_el": U_el,
            "U_spring_g": U_spring_g,
            "U_end": U_end,
            "Pi": Pi,
            "E_lumped": k_top * x_top * x_top / 2 + k_bot * x_bot * x_bot / 2,
        }

    W = Fraction(6)
    s12_0 = eval_stack(k1, W, k2, W, Fraction(0))
    s12_9 = eval_stack(k1, W, k2, W, F9)
    s21_0 = eval_stack(k2, W, k1, W, Fraction(0))
    s21_9 = eval_stack(k2, W, k1, W, F9)

    assert_eq("12_X0", s12_0["X"], Fraction(1, 12), checks)
    assert_eq("12_X9", s12_9["X"], Fraction(11, 60), checks)
    assert_eq("12_dX", s12_9["X"] - s12_0["X"], Fraction(1, 10), checks)
    assert_eq("12_apparent_k", F9 / s12_9["X"], Fraction(540, 11), checks)

    assert_eq("21_X0", s21_0["X"], Fraction(1, 20), checks)
    assert_eq("21_X9", s21_9["X"], Fraction(3, 20), checks)
    assert_eq("21_dX", s21_9["X"] - s21_0["X"], Fraction(1, 10), checks)
    assert_eq("21_apparent_k", F9 / s21_9["X"], Fraction(60), checks)
    assert_eq("offset_12_minus_21", s12_9["X"] - s21_9["X"], Fraction(1, 30), checks)
    assert_eq("offset_independent_of_F", s12_0["X"] - s21_0["X"], s12_9["X"] - s21_9["X"], checks)

    assert_eq("12_xa_9", s12_9["xa"], Fraction(3, 20), checks)
    assert_eq("12_xb_9", s12_9["xb"], Fraction(1, 30), checks)
    assert_eq("12_U_el_9", s12_9["U_el"], Fraction(47, 30), checks)
    assert_eq("12_Ug_9", s12_9["U_spring_g"], Fraction(-89, 60), checks)
    assert_eq("12_Uend_9", s12_9["U_end"], Fraction(-33, 20), checks)
    assert_eq("12_Pi_9", s12_9["Pi"], Fraction(-47, 30), checks)

    assert_eq("21_xa_9", s21_9["xa"], Fraction(1, 20), checks)
    assert_eq("21_xb_9", s21_9["xb"], Fraction(1, 10), checks)
    assert_eq("21_U_el_9", s21_9["U_el"], Fraction(16, 15), checks)
    assert_eq("21_Ug_9", s21_9["U_spring_g"], Fraction(-47, 60), checks)
    assert_eq("21_Uend_9", s21_9["U_end"], Fraction(-27, 20), checks)
    assert_eq("21_Pi_9", s21_9["Pi"], Fraction(-16, 15), checks)

    assert_eq("E12_minus_E21", s12_9["U_el"] - s21_9["U_el"], Fraction(1, 2), checks)
    assert_eq("lumped_miss_12", s12_9["U_el"] - s12_9["E_lumped"], Fraction(1, 60), checks)
    assert_eq("lumped_miss_21", s21_9["U_el"] - s21_9["E_lumped"], Fraction(1, 60), checks)

    assert_eq("12_U_el_0", s12_0["U_el"], Fraction(11, 30), checks)
    assert_eq("21_U_el_0", s21_0["U_el"], Fraction(1, 6), checks)
    assert_eq("12_dU_el", s12_9["U_el"] - s12_0["U_el"], Fraction(6, 5), checks)
    assert_eq("21_dU_el", s21_9["U_el"] - s21_0["U_el"], Fraction(9, 10), checks)
    assert_eq("12_grav_loss", s12_0["U_spring_g"] - s12_9["U_spring_g"], Fraction(3, 4), checks)
    assert_eq("21_grav_loss", s21_0["U_spring_g"] - s21_9["U_spring_g"], Fraction(9, 20), checks)
    assert_eq("12_end_work", (s12_9["U_el"] - s12_0["U_el"]) + (s12_9["U_spring_g"] - s12_0["U_spring_g"]), Fraction(9, 20), checks)
    assert_eq("21_end_work", (s21_9["U_el"] - s21_0["U_el"]) + (s21_9["U_spring_g"] - s21_0["U_spring_g"]), Fraction(9, 20), checks)

    # Control: W1 = 9 N, W2 = 3 N (k1*W1 == k2*W2 == 1080)
    c12_0 = eval_stack(k1, Fraction(9), k2, Fraction(3), Fraction(0))
    c12_9 = eval_stack(k1, Fraction(9), k2, Fraction(3), F9)
    c21_0 = eval_stack(k2, Fraction(3), k1, Fraction(9), Fraction(0))
    c21_9 = eval_stack(k2, Fraction(3), k1, Fraction(9), F9)
    assert_eq("ctrl_12_X0", c12_0["X"], Fraction(1, 15), checks)
    assert_eq("ctrl_21_X0", c21_0["X"], Fraction(1, 15), checks)
    assert_eq("ctrl_12_X9", c12_9["X"], Fraction(1, 6), checks)
    assert_eq("ctrl_21_X9", c21_9["X"], Fraction(1, 6), checks)
    assert_eq("ctrl_apparent_k", F9 / c12_9["X"], Fraction(54), checks)
    assert_eq("ctrl_secant_k", F9 / (c12_9["X"] - c12_0["X"]), Fraction(90), checks)

    # N = 16 Riemann sums for upper spring in order 1 -> 2 at 9 N
    N = 16
    du = Fraction(1, N)
    assert_eq("riemann_N16_left", sum((F9 + W + W * i * du) * du / k1 for i in range(N)), Fraction(19, 128), checks)
    assert_eq("riemann_N16_mid", sum((F9 + W + W * (i + Fraction(1, 2)) * du) * du / k1 for i in range(N)), Fraction(3, 20), checks)
    assert_eq("riemann_N16_right", sum((F9 + W + W * (i + 1) * du) * du / k1 for i in range(N)), Fraction(97, 640), checks)

    # Guided parallel check with self-weight
    x_par_0 = ((W + W) / 2) / (k1 + k2)
    T1_0 = k1 * x_par_0 - W / 2
    T2_0 = k2 * x_par_0 - W / 2
    assert_eq("guided_x_0", x_par_0, Fraction(1, 80), checks)
    assert_eq("guided_T1_0", T1_0, Fraction(-3, 2), checks)
    assert_eq("guided_T2_0", T2_0, Fraction(3, 2), checks)
    assert_eq("guided_u_zero", -T1_0 / W, Fraction(1, 4), checks)
    assert_eq("guided_F_T1_zero", (k1 + k2) * (W / (2 * k1)) - (W + W) / 2, Fraction(6), checks)
    x_par_9 = (F9 + (W + W) / 2) / (k1 + k2)
    assert_eq("guided_x_9", x_par_9, Fraction(1, 32), checks)
    assert_eq("guided_T1_9", k1 * x_par_9 - W / 2, Fraction(3, 4), checks)
    assert_eq("guided_T2_9", k2 * x_par_9 - W / 2, Fraction(33, 4), checks)

    # 2. Contact laws & Legendre duality
    P1, P2 = Fraction(3), Fraction(6)

    def x_init(F):
        return max(F - P1, Fraction(0)) / k1 + max(F - P2, Fraction(0)) / k2

    def U_init(F):
        x1 = max(F - P1, Fraction(0)) / k1
        x2 = max(F - P2, Fraction(0)) / k2
        return P1 * x1 + k1 * x1 * x1 / 2 + P2 * x2 + k2 * x2 * x2 / 2

    def Ustar_init(F):
        pts = sorted({p for p in (Fraction(0), Fraction(3), Fraction(6), F) if p <= F})
        return sum((x_init(a) + x_init(b)) * (b - a) / 2 for a, b in zip(pts, pts[1:]))

    assert_eq("init_x_3", x_init(Fraction(3)), Fraction(0), checks)
    assert_eq("init_x_5", x_init(Fraction(5)), Fraction(1, 60), checks)
    assert_eq("init_x_6", x_init(Fraction(6)), Fraction(1, 40), checks)
    assert_eq("init_x_9", x_init(F9), Fraction(7, 120), checks)
    assert_eq("init_x_9_formula", (F9 - Fraction(15, 4)) / 90, Fraction(7, 120), checks)
    assert_eq("init_U_9", U_init(F9), Fraction(29, 80), checks)
    assert_eq("init_Ustar_9", Ustar_init(F9), Fraction(13, 80), checks)
    assert_eq("init_Fx_9", F9 * x_init(F9), Fraction(21, 40), checks)
    assert_eq("init_legendre_9", U_init(F9) + Ustar_init(F9), F9 * x_init(F9), checks)

    # Negative control: omitting opening forces breaks U + U* == F*x
    x1_9, x2_9 = (F9 - P1) / k1, (F9 - P2) / k2
    U_skip = k1 * x1_9 * x1_9 / 2 + k2 * x2_9 * x2_9 / 2
    assert U_skip + Ustar_init(F9) != F9 * x_init(F9)
    checks.append("init_neg_ctrl_skip_preload_fails")

    lim1, lim2 = Fraction(1, 40), Fraction(1, 20)

    def x_stop(F):
        return min(F / k1, lim1) + min(F / k2, lim2)

    def U_stop(F):
        x1 = min(F / k1, lim1)
        x2 = min(F / k2, lim2)
        return k1 * x1 * x1 / 2 + k2 * x2 * x2 / 2

    def Ustar_stop(F):
        pts = sorted({p for p in (Fraction(0), Fraction(3), Fraction(18), F) if p <= F})
        return sum((x_stop(a) + x_stop(b)) * (b - a) / 2 for a, b in zip(pts, pts[1:]))

    assert_eq("stop_x_3", x_stop(Fraction(3)), Fraction(1, 30), checks)
    assert_eq("stop_x_9", x_stop(F9), Fraction(1, 20), checks)
    assert_eq("stop_wrong_9", lim1 + (F9 - Fraction(3)) / k2, Fraction(1, 24), checks)
    assert_eq("stop_U_9", U_stop(F9), Fraction(3, 20), checks)
    assert_eq("stop_Ustar_9", Ustar_stop(F9), Fraction(3, 10), checks)
    assert_eq("stop_Fx_9", F9 * x_stop(F9), Fraction(9, 20), checks)
    assert_eq("stop_legendre_9", U_stop(F9) + Ustar_stop(F9), F9 * x_stop(F9), checks)
    assert_eq("stop_x_18", x_stop(Fraction(18)), Fraction(3, 40), checks)
    assert_eq("stop_U_18", U_stop(Fraction(18)), Fraction(39, 80), checks)
    assert_eq("stop_U_21", U_stop(Fraction(21)), Fraction(39, 80), checks)
    assert_eq("stop_Ustar_18", Ustar_stop(Fraction(18)), Fraction(69, 80), checks)
    assert_eq("stop_Ustar_21", Ustar_stop(Fraction(21)), Fraction(87, 80), checks)

    delta = Fraction(1, 100)
    F_contact = k1 * delta
    assert_eq("gap_F_contact", F_contact, Fraction(6, 5), checks)

    def x_gap(F):
        return F / k1 if F <= F_contact else (F + k2 * delta) / (k1 + k2)

    def U_gap(F):
        x = x_gap(F)
        d2 = max(x - delta, Fraction(0))
        return k1 * x * x / 2 + k2 * d2 * d2 / 2

    def Ustar_gap(F):
        pts = sorted({p for p in (Fraction(0), F_contact, F) if p <= F})
        return sum((x_gap(a) + x_gap(b)) * (b - a) / 2 for a, b in zip(pts, pts[1:]))

    xg9 = x_gap(F9)
    assert_eq("gap_x_9", xg9, Fraction(21, 800), checks)
    assert_eq("gap_F1_9", k1 * xg9, Fraction(63, 20), checks)
    assert_eq("gap_F2_9", k2 * (xg9 - delta), Fraction(117, 20), checks)
    assert_eq("gap_ratio_no_gap", xg9 / (F9 / (k1 + k2)), Fraction(7, 5), checks)
    assert_eq("gap_U1_9", k1 * xg9 * xg9 / 2, Fraction(1323, 32000), checks)
    assert_eq("gap_U2_9", k2 * (xg9 - delta) ** 2 / 2, Fraction(1521, 32000), checks)
    assert_eq("gap_U_9", U_gap(F9), Fraction(711, 8000), checks)
    assert_eq("gap_Ustar_9", Ustar_gap(F9), Fraction(1179, 8000), checks)
    assert_eq("gap_Fx_9", F9 * xg9, Fraction(189, 800), checks)
    assert_eq("gap_legendre_9", U_gap(F9) + Ustar_gap(F9), F9 * xg9, checks)

    # 3. Rounding and flooring
    c1_mm, c2_mm = Fraction(1000, 120), Fraction(1000, 360)
    assert_eq("c1_mm", c1_mm, Fraction(25, 3), checks)
    assert_eq("c2_mm", c2_mm, Fraction(25, 9), checks)
    sum_fl = math.floor(c1_mm) + math.floor(c2_mm)
    assert_eq("floor_each_sum_mm", sum_fl, 10, checks)
    assert_eq("floor_each_x_mm", sum_fl * 9, 90, checks)
    assert_eq("floor_each_rel_err", Fraction(90 - 100, 100), Fraction(-1, 10), checks)
    assert_eq("resistor_inv_ohm", Fraction(1000, sum_fl), Fraction(100), checks)
    assert_eq("resistor_rel_err", Fraction(100 - 90, 90), Fraction(1, 9), checks)
    assert_eq("add_then_floor_x_mm", math.floor(c1_mm + c2_mm) * 9, 99, checks)

    def fl(a: int, b: int) -> int:
        return (a * b) // (a + b)

    assert_eq("tbl_236", (fl(2, 3), fl(3, 6), fl(fl(2, 3), 6), fl(2, fl(3, 6))), (1, 2, 0, 1), checks)
    assert_eq("tbl_3824", (fl(3, 8), fl(8, 24), fl(fl(3, 8), 24), fl(3, fl(8, 24))), (2, 6, 1, 2), checks)
    assert_eq("tbl_100_150_300", (fl(100, 150), fl(150, 300), fl(fl(100, 150), 300), fl(100, fl(150, 300))), (60, 100, 50, 50), checks)

    total = disagree = disagree_pos = zero_inter = zero_inter_disagree = max_diff = 0
    first_dis = first_dis_pos = None
    for a in range(1, 31):
        for b in range(1, 31):
            ab = fl(a, b)
            for c in range(1, 31):
                total += 1
                bc = fl(b, c)
                left = fl(ab, c)
                right = fl(a, bc)
                if ab == 0 or bc == 0:
                    zero_inter += 1
                    if left != right:
                        zero_inter_disagree += 1
                if left != right:
                    disagree += 1
                    max_diff = max(max_diff, abs(left - right))
                    if first_dis is None:
                        first_dis = (a, b, c)
                    if left > 0 and right > 0:
                        disagree_pos += 1
                        if first_dis_pos is None:
                            first_dis_pos = (a, b, c)
                K = Fraction(a * b * c, a * b + b * c + c * a)
                fK = math.floor(K)
                assert left in (fK - 1, fK) and right in (fK - 1, fK)

    assert_eq("scan_total", total, 27000, checks)
    assert_eq("scan_first_dis", first_dis, (2, 3, 6), checks)
    assert_eq("scan_first_dis_pos", first_dis_pos, (3, 8, 24), checks)
    assert_eq("scan_disagree", disagree, 6890, checks)
    assert_eq("scan_disagree_pos", disagree_pos, 5074, checks)
    assert_eq("scan_zero_inter", zero_inter, 2611, checks)
    assert_eq("scan_zero_inter_disagree", zero_inter_disagree, 0, checks)
    assert_eq("scan_max_diff", max_diff, 1, checks)

    rng = random.Random(42)
    for _ in range(5000):
        a, b, c = rng.randint(1, 10000), rng.randint(1, 10000), rng.randint(1, 10000)
        K = Fraction(a * b * c, a * b + b * c + c * a)
        fK = math.floor(K)
        l, r = fl(fl(a, b), c), fl(a, fl(b, c))
        assert l in (fK - 1, fK) and r in (fK - 1, fK) and abs(l - r) <= 1
    checks.append("random_5000_bound_check")

    print(f"PASS: {len(checks)} independent checks passed.")
    print(
        f"Summary: 1->2 X(0)=1/12 X(9)=11/60; 2->1 X(0)=1/20 X(9)=3/20; "
        f"dX_order=1/30 m; dE_order=1/2 J; tared=100 mm; "
        f"[1..30]^3: total={total}, disagree={disagree}, pos={disagree_pos}, "
        f"zero_inter={zero_inter}, zero_inter_disagree={zero_inter_disagree}, max_diff={max_diff}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
