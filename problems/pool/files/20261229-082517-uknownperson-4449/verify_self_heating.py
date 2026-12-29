"""Independent verification for legacy-a50e6de5a43f (self-heating and rounding).

Recomputes every numerical example, lexicographic minimum failure search on
[0, 255]^3, exhaustive single-resistor scan on [1, 255]^2, fixed-point
iteration check, carbon NTC control, and pre-input rounding error grid on
0.0..10.0 ohm (step 0.1 ohm). Standard library only; executes no author code.
"""
from __future__ import annotations

from decimal import Decimal as D, ROUND_DOWN, ROUND_HALF_EVEN, ROUND_HALF_UP
from fractions import Fraction as F


def check(name: str, got, expected, passed: list[str]) -> None:
    if got != expected:
        raise AssertionError(f"{name}: got {got!r}, expected {expected!r}")
    passed.append(name)


def steady_R(alpha: F, theta: F, i: int, r0: int) -> F | None:
    x = alpha * theta * i * i * r0
    return F(r0) / (1 - x) if x < 1 else None


def main() -> int:
    passed: list[str] = []
    CU = F(39, 10000)   # 0.0039 /C
    NI = F(4, 10000)    # 0.0004 /C
    CA = F(-5, 10000)   # -0.0005 /C

    # 1. Nichrome positive examples: theta = 1 K/W, r1 = 12, r2 = 18 ohm
    for i, exp_R1, exp_R2, exp_P, exp_err, exp_dT1, exp_dT2 in [
        (1, "12.0579", "18.1305", "30.1884", "0.0063", "12.06", "18.13"),
        (2, "12.2349", "18.5338", "61.5374", "0.0256", "48.94", "74.14"),
    ]:
        R1 = steady_R(NI, F(1), i, 12)
        R2 = steady_R(NI, F(1), i, 18)
        assert R1 is not None and R2 is not None
        P_v = i * (R1 + R2)
        K_v = i * (12 + 18)
        err = (P_v - K_v) / K_v
        dT1 = F(1) * i * i * R1
        dT2 = F(1) * i * i * R2
        print(
            f"ni i={i}: K={K_v} V, R1={float(R1):.4f}, R2={float(R2):.4f}, "
            f"P={float(P_v):.4f} V, err={float(err):.4%}, dT1={float(dT1):.2f} K, dT2={float(dT2):.2f} K"
        )
        check(f"ni_i{i}_K", K_v, 30 * i, passed)
        check(f"ni_i{i}_R1_4dp", f"{float(R1):.4f}", exp_R1, passed)
        check(f"ni_i{i}_R2_4dp", f"{float(R2):.4f}", exp_R2, passed)
        check(f"ni_i{i}_P_4dp", f"{float(P_v):.4f}", exp_P, passed)
        check(f"ni_i{i}_err_4dp", f"{float(err):.4f}", exp_err, passed)
        check(f"ni_i{i}_dT1_2dp", f"{float(dT1):.2f}", exp_dT1, passed)
        check(f"ni_i{i}_dT2_2dp", f"{float(dT2):.2f}", exp_dT2, passed)

    # 2. Copper theta = 10 K/W single resistors 1..5 ohm at 1 A
    for r, exp_err in [(1, "0.0406"), (2, "0.0846"), (3, "0.1325"), (4, "0.1848"), (5, "0.2422")]:
        R = steady_R(CU, F(10), 1, r)
        assert R is not None
        err = (R - r) / r
        check(f"cu_{r}_err", f"{float(err):.4f}", exp_err, passed)
    check("cu_1_dT", f"{float(10 * steady_R(CU, F(10), 1, 1)):.2f}", "10.41", passed)
    check("cu_5_dT", f"{float(10 * steady_R(CU, F(10), 1, 5)):.2f}", "62.11", passed)

    # Fixed-point iteration cross-check R <- R0 * (1 + alpha * theta * I^2 * R)
    for r0, exp_R in [(1, "1.0406"), (5, "6.2112")]:
        R_fp = float(r0)
        for _ in range(2000):
            R_fp = r0 * (1 + float(CU) * 10 * 1 * 1 * R_fp)
        check(f"cu_fp_r{r0}", f"{R_fp:.4f}", exp_R, passed)

    R5 = steady_R(CU, F(10), 1, 5)
    assert R5 is not None
    check("cu_5_plus_5_P", f"{float(2 * R5):.4f}", "12.4224", passed)
    check("cu_1_26_x2", CU * 10 * 1 * 1 * 26, F(1014, 1000), passed)
    check("cu_1_26_none", steady_R(CU, F(10), 1, 26), None, passed)
    check("p_min_1A_1ohm", 1 * 1 * 1, 1, passed)
    check("p_max_255A_510ohm", 255 * 255 * 510, 33162750, passed)

    # 3. Lexicographic minimum failure search on [0, 255]^3 (|P - K|/K > 1%)
    def first_fail(alpha: F, theta: F):
        for i in range(256):
            for r1 in range(256):
                for r2 in range(256):
                    K = i * (r1 + r2)
                    if K == 0:
                        continue
                    R1 = steady_R(alpha, theta, i, r1)
                    R2 = steady_R(alpha, theta, i, r2)
                    if R1 is None or R2 is None:
                        return (i, r1, r2), None
                    err = abs(i * (R1 + R2) - K) / K
                    if err > F(1, 100):
                        return (i, r1, r2), err
        return None, None

    f_cu, e_cu = first_fail(CU, F(10))
    f_ni, e_ni = first_fail(NI, F(1))
    print(f"first_fail CU: {f_cu}, err={float(e_cu):.6f}; NI: {f_ni}, err={float(e_ni):.6f}")
    check("first_cu", f_cu, (1, 0, 1), passed)
    check("first_ni", f_ni, (1, 0, 25), passed)
    check("first_ni_err", f"{float(e_ni):.4f}", "0.0101", passed)

    # 4. Exhaustive single-resistor scan on i, r in [1, 255] (65,025 pairs)
    for tag, alpha, theta, exp_run, exp_ok, exp_over in [
        ("cu", CU, F(10), 64990, 0, 35),
        ("ni", NI, F(1), 63624, 33, 1368),
    ]:
        runaway = ok = over = 0
        for i in range(1, 256):
            for r in range(1, 256):
                R = steady_R(alpha, theta, i, r)
                if R is None:
                    runaway += 1
                elif abs(R / r - 1) <= F(1, 100):
                    ok += 1
                else:
                    over += 1
        print(f"scan {tag}: total={runaway + ok + over}, runaway={runaway}, ok1pct={ok}, over1pct={over}")
        check(f"scan_{tag}_runaway", runaway, exp_run, passed)
        check(f"scan_{tag}_ok", ok, exp_ok, passed)
        check(f"scan_{tag}_over", over, exp_over, passed)

    i2r_pairs = [(i, r) for i in range(1, 256) for r in range(1, 256) if i * i * r <= 24]
    by_i = {i: sum(1 for ii, _ in i2r_pairs if ii == i) for i in range(1, 5)}
    check("ni_closed_form_count", len(i2r_pairs), 33, passed)
    check("ni_closed_form_by_i", by_i, {1: 24, 2: 6, 3: 2, 4: 1}, passed)
    check("ni_threshold_ratio", F(1, 101) / (NI * 1), F(2500, 101), passed)

    # 5. Carbon NTC control: alpha = -0.0005 /C, theta = 10 K/W, 1 A, 5 ohm
    R_c = steady_R(CA, F(10), 1, 5)
    assert R_c is not None
    check("carbon_R", f"{float(R_c):.3f}", "4.878", passed)
    check("carbon_err", f"{float((R_c - 5) / 5):.4f}", "-0.0244", passed)
    check("carbon_K_minus_P_over_P", f"{float((5 - R_c) / R_c):.3f}", "0.025", passed)

    # 6. Pre-input rounding defect on grid 0.0..10.0 ohm (step 0.1 ohm)
    g = [D(k) / 10 for k in range(101)]
    for name, mode, exp_05, exp_worst in [
        ("HALF_EVEN", ROUND_HALF_EVEN, 0, D("1.0")),
        ("HALF_UP", ROUND_HALF_UP, 4, D("1.0")),
        ("DOWN", ROUND_DOWN, 0, D("1.8")),
    ]:
        q = lambda d, m=mode: int(d.quantize(D(1), rounding=m))
        val_05 = 2 * (q(D("0.5")) + q(D("0.5")))
        worst = max(abs(q(a) + q(b) - (a + b)) for a in g for b in g)
        print(f"round {name}: 2A*(0.5+0.5)={val_05} V, worst={worst} V/A")
        check(f"round_{name}_05", val_05, exp_05, passed)
        check(f"round_{name}_worst", worst, exp_worst, passed)

    sum_first_worst = max(
        abs(int((a + b).quantize(D(1), rounding=ROUND_HALF_EVEN)) - (a + b))
        for a in g
        for b in g
    )
    check("round_sum_first_worst", sum_first_worst, D("0.5"), passed)
    check("round_current_05A", 0 * (255 + 255), 0, passed)
    check("round_common_unit_half_ohm", 2 * (1 + 1), 4, passed)

    print(f"PASS: {len(passed)} independent checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
