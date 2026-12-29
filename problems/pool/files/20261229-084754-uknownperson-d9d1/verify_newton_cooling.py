"""Independent verification for legacy-cb82eb448265 (Newton 1701 cooling).

Uses composite Simpson quadrature (N=4000), exact Fractions, independent RK4
(dt=0.01 s), and centered-difference ODE residual checking. Standard library
only; executes no author-supplied code.
"""
from __future__ import annotations

from fractions import Fraction as F
import math


def check(name: str, got, expected, passed: list[str]) -> None:
    if got != expected:
        raise AssertionError(f"{name}: got {got!r}, expected {expected!r}")
    passed.append(name)


def simpson_int(f, a: float, b: float, n: int = 4000) -> float:
    assert n % 2 == 0
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 == 1 else 2) * f(a + i * h)
    return s * h / 3.0


def main() -> int:
    passed: list[str] = []

    # 1. Newton 1701 table: 17 arithmetic-geometric pairs P = 12 * 2^(g - 1)
    table = [
        ("12", F(12), F(1)),
        ("14 3/11", F(157, 11), F(5, 4)),
        ("17", F(17), F(3, 2)),
        ("20 2/11", F(222, 11), F(7, 4)),
        ("24", F(24), F(2)),
        ("28 6/11", F(314, 11), F(9, 4)),
        ("34", F(34), F(5, 2)),
        ("40 4/11", F(444, 11), F(11, 4)),
        ("48", F(48), F(3)),
        ("57", F(57), F(13, 4)),
        ("68", F(68), F(7, 2)),
        ("81", F(81), F(15, 4)),
        ("96", F(96), F(4)),
        ("114", F(114), F(17, 4)),
        ("136", F(136), F(9, 2)),
        ("161", F(161), F(19, 4)),
        ("192", F(192), F(5)),
    ]
    check("table_len", len(table), 17, passed)
    check("doubling_14_3_11", 2 * F(157, 11), F(314, 11), passed)
    check("doubling_20_2_11", 2 * F(222, 11), F(444, 11), passed)
    max_q_err = max(abs(float(pr) - 12.0 * (2.0 ** float(g - 1))) for _, pr, g in table if pr.denominator == 11)
    max_i_err = max(abs(float(pr) - 12.0 * (2.0 ** float(g - 1))) for _, pr, g in table if g > F(3))
    check("max_q_err_6dp", f"{max_q_err:.6f}", "0.004484", passed)
    check("max_i_err_6dp", f"{max_i_err:.6f}", "0.452112", passed)

    # 2. p. 828 linseed-oil volumes vs simplified ratios (exact Fraction)
    v0, dv_b = 10000, 256
    for name, vol, ratio, exp_pv, exp_rat in [
        ("body", 10256, F(40, 39), F(12), F(12)),
        ("water_begin_boil", 10705, F(15, 14), F(2115, 64), F(234, 7)),
        ("water_vehement_boil", 10725, F(15, 14), F(2175, 64), F(234, 7)),
        ("tin_begin_freeze", 11516, F(15, 13), F(1137, 16), F(72)),
        ("tin_fully_frozen", 11496, F(23, 20), F(561, 8), F(351, 5)),
    ]:
        pv = F(12 * (vol - v0), dv_b)
        pr_rat = F(12) * (ratio - 1) / (F(40, 39) - 1)
        check(f"oil_{name}_vol", pv, exp_pv, passed)
        check(f"oil_{name}_rat", pr_rat, exp_rat, passed)
    check("tin_11516_diff_from_72", F(1137, 16) - 72, F(-15, 16), passed)
    check("tin_11536_exact_72", F(12 * (11536 - 10000), 256), F(72), passed)

    # 3. Parts A-C exact rational controls
    geo = [F(4), F(2), F(1), F(1, 2)]
    lin = [F(4), F(2), F(0), F(-2)]
    check("geo_not_lin", (geo[1] ** 2 == geo[0] * geo[2]) and (geo[0] + geo[2] != 2 * geo[1]), True, passed)
    check("lin_not_geo", (lin[0] + lin[2] == 2 * lin[1]) and (lin[1] ** 2 != lin[0] * lin[2]), True, passed)
    for shift in (F(0), F(27315, 100), F(-100)):
        c = [F(20) + shift + F(80) * (F(1, 2) ** n) - shift for n in range(4)]
        check(f"shift_inv_{shift}", c, [F(100), F(60), F(40), F(30)], passed)
    for kdt, exp_y4 in [(F(1, 2), F(5)), (F(1), F(0)), (F(3, 2), F(5)), (F(2), F(80)), (F(5, 2), F(405))]:
        check(f"euler4_{kdt}", F(80) * (1 - kdt) ** 4, exp_y4, passed)

    # 4. Radiation + convection (composite Simpson N=4000 vs RK4 dt=0.01 s)
    sigma, eps, K0 = 5.67e-8, 0.8, 273.15
    mcA = 7870.0 * 450.0 * 0.005
    h_rad = lambda T, ta: eps * sigma * (T * T + ta * ta) * (T + ta)
    ta10 = 10.0 + K0
    h0 = 4.0 * eps * sigma * (ta10 ** 3)
    check("h_rad_10C", f"{h0:.6f}", "4.118914", passed)

    def t_cool(T1: float, T2: float, Ta: float, h: float) -> float:
        ta = Ta + K0
        return mcA * simpson_int(lambda T: 1.0 / ((h + h_rad(T, ta)) * (T - ta)), T2 + K0, T1 + K0, n=4000)

    def rk4_times(h: float, dt: float = 0.01) -> dict[float, float]:
        T = 1000.0 + K0
        t = 0.0
        marks = [631.0, 327.0, 271.4, 232.0, 36.0]
        cr: dict[float, float] = {}
        f = lambda Tv: -(h * (Tv - ta10) + eps * sigma * (Tv ** 4 - ta10 ** 4)) / mcA
        while marks:
            k1 = f(T)
            k2 = f(T + 0.5 * dt * k1)
            k3 = f(T + 0.5 * dt * k2)
            k4 = f(T + dt * k3)
            Tn = T + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            while marks and Tn <= marks[0] + K0 < T:
                m = marks.pop(0)
                cr[m] = t + dt * (T - (m + K0)) / (T - Tn)
            T = Tn
            t += dt
        return cr

    for h, exp_sb, exp_pb, exp_bi in [
        (10.0, "389.80", "292.73", "259.73"),
        (25.0, "450.76", "305.47", "264.37"),
        (50.0, "503.20", "313.68", "267.16"),
        (100.0, "549.83", "319.44", "269.04"),
    ]:
        keff = math.log(222.0 / 26.0) / t_cool(232.0, 36.0, 10.0, h)
        sb = 10.0 + 222.0 * math.exp(keff * t_cool(631.0, 232.0, 10.0, h))
        pb = 10.0 + 222.0 * math.exp(keff * t_cool(327.0, 232.0, 10.0, h))
        bi = 10.0 + 222.0 * math.exp(keff * t_cool(271.4, 232.0, 10.0, h))
        cr = rk4_times(h, 0.01)
        ke_r = math.log(222.0 / 26.0) / (cr[36.0] - cr[232.0])
        sb_r = 10.0 + 222.0 * math.exp(ke_r * (cr[232.0] - cr[631.0]))
        pb_r = 10.0 + 222.0 * math.exp(ke_r * (cr[232.0] - cr[327.0]))
        bi_r = 10.0 + 222.0 * math.exp(ke_r * (cr[232.0] - cr[271.4]))
        mdiff = max(abs(sb - sb_r), abs(pb - pb_r), abs(bi - bi_r))
        print(f"h={h:5.1f}: Sb={sb:.2f}, Pb={pb:.2f}, Bi={bi:.2f} | simp-vs-rk4={mdiff:.2e}")
        check(f"h{int(h)}_Sb", f"{sb:.2f}", exp_sb, passed)
        check(f"h{int(h)}_Pb", f"{pb:.2f}", exp_pb, passed)
        check(f"h{int(h)}_Bi", f"{bi:.2f}", exp_bi, passed)
        assert mdiff < 2e-6

    check("bi_81_scales", (round(81 * 3.0, 1), round(81 * 100 / 33, 1), round(81 * 100 / 34, 1)), (243.0, 245.5, 238.2), passed)
    check("sb_146_scales", (round(146 * 3.0, 1), round(146 * 100 / 33, 1), round(146 * 100 / 34, 1)), (438.0, 442.4, 429.4), passed)

    # 5. Cooling-time uniform bound & fixed-time Gronwall envelope (delta = 0.10)
    check("eta0_h10", f"{h0 / 10.0:.4f}", "0.4119", passed)
    check("eta0_h25", f"{h0 / 25.0:.4f}", "0.1648", passed)
    for h, exp_tc in [(50.0, "47.04"), (100.0, "190.54")]:
        lo, hi = 10.0, 2000.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if h_rad(mid + K0, ta10) / h <= 0.10:
                lo = mid
            else:
                hi = mid
        check(f"Tcrit_h{int(h)}", f"{lo:.2f}", exp_tc, passed)
        tex = t_cool(lo, 20.0, 10.0, h)
        tcv = (mcA / h) * math.log((lo - 10.0) / (20.0 - 10.0))
        rel = 1.0 - tex / tcv
        assert 0.0 < rel < 1.0 / 11.0
        print(f"Tcrit h={int(h)}: {lo:.2f} C, time_rel_err={rel:.4f} < 1/11 ({1/11:.4f})")

    h_f, dt = 100.0, 0.01
    k_conv = h_f / mcA
    T = 190.0 + K0
    f100 = lambda Tv: -(h_f * (Tv - ta10) + eps * sigma * (Tv ** 4 - ta10 ** 4)) / mcA
    exp_ft = {200: ("0.0769", "0.1068"), 500: ("0.1476", "0.2460"), 1000: ("0.2426", "0.4315")}
    for step in range(1, 100001):
        k1 = f100(T)
        k2 = f100(T + 0.5 * dt * k1)
        k3 = f100(T + 0.5 * dt * k2)
        k4 = f100(T + dt * k3)
        T += (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if step % 100 == 0 and (step // 100) in exp_ft:
            ts = step // 100
            rel = 1.0 - (T - ta10) / (180.0 * math.exp(-k_conv * ts))
            bnd = 1.0 - math.exp(-0.1 * k_conv * ts)
            er, eb = exp_ft[ts]
            check(f"ft_{ts}_rel", f"{rel:.4f}", er, passed)
            check(f"ft_{ts}_bnd", f"{bnd:.4f}", eb, passed)
            assert rel <= bnd
            print(f"fixed-time t={ts}s: rel={rel:.4f} <= bound={bnd:.4f}")

    # 6. Pure natural convection closed-form (eps = 0) & residual check
    u0, kap, t_test, eps_h = 222.0, 1e-3, 123.0, 1e-6
    u_fn = lambda t: (u0 ** (-0.25) + 0.25 * kap * t) ** (-4.0)
    du_num = (u_fn(t_test + eps_h) - u_fn(t_test - eps_h)) / (2.0 * eps_h)
    du_rhs = -kap * (u_fn(t_test) ** 1.25)
    assert abs(du_num - du_rhs) / abs(du_rhs) < 1e-7
    passed.append("natconv_ode_residual_verified")

    for Ta_v, exp_vals in [
        (10.0, {"Bi": "260.55", "Pb": "297.22", "Sb": "450.62", "1000C": "579.89"}),
        (0.0, {"Bi": "261.78", "Pb": "300.36", "Sb": "464.87", "1000C": "606.47"}),
    ]:
        d1, d2 = 232.0 - Ta_v, 36.0 - Ta_v
        for nm, Ttr in [("Bi", 271.4), ("Pb", 327.0), ("Sb", 631.0), ("1000C", 1000.0)]:
            dh = Ttr - Ta_v
            rt = (d1 ** (-0.25) - dh ** (-0.25)) / (d2 ** (-0.25) - d1 ** (-0.25))
            tinf = Ta_v + d1 * ((d1 / d2) ** rt)
            check(f"nat_Ta{int(Ta_v)}_{nm}", f"{tinf:.2f}", exp_vals[nm], passed)

    for h, exp_list in [
        (25.0, ["453.27", "452.07", "450.76", "449.31"]),
        (50.0, ["505.48", "504.38", "503.20", "501.91"]),
    ]:
        for Ta_v, ev in zip((0.0, 5.0, 10.0, 15.0), exp_list):
            ke = math.log((232.0 - Ta_v) / (36.0 - Ta_v)) / t_cool(232.0, 36.0, Ta_v, h)
            val = Ta_v + (232.0 - Ta_v) * math.exp(ke * t_cool(631.0, 232.0, Ta_v, h))
            check(f"sens_h{int(h)}_Ta{int(Ta_v)}", f"{val:.2f}", ev, passed)

    print(f"PASS: {len(passed)} independent checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
