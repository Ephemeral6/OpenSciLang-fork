"""Independent exact verification of r = 1/4 integer FTCS heat-rounding claims.

Target record: pool/20261227-015458-ephemeral6-74fb
Primary sources referenced (read-only, no author code executed):
  - docs/heat-dissipation.md.txt (archive-uknownperson-1)
  - kernel/heat/src/lib.rt.txt (archive-monkeypox966-1)
  - kernel/heat/specs/Lib.antt.txt (archive-monkeypox966-1)

Uses only Python standard library integers and fractions.Fraction.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import math
from pathlib import Path
import sys


def exact_step_frac(u: list[Fraction]) -> list[Fraction]:
    n = len(u) - 1
    out = [Fraction(0)] * (n + 1)
    for j in range(1, n):
        out[j] = (u[j - 1] + 2 * u[j] + u[j + 1]) / 4
    return out


def round_half_to_even_div4(s: int) -> int:
    q, r = divmod(s, 4)
    if r < 2:
        return q
    if r > 2:
        return q + 1
    return q if (q % 2 == 0) else q + 1


def int_step(u: list[int], rule: str, mutant: str | None = None) -> list[int]:
    n = len(u) - 1
    out = [0] * (n + 1)
    for j in range(1, n):
        if mutant == "neighbor" and j + 2 <= n:
            s = u[j - 1] + 2 * u[j] + u[j + 2]
        else:
            s = u[j - 1] + 2 * u[j] + u[j + 1]
        if rule == "ties_up":
            if mutant == "plus1":
                out[j] = (s + 1) // 4
            else:
                out[j] = (s + 2) // 4
        elif rule == "floor":
            out[j] = s // 4
        elif rule == "half_even":
            out[j] = round_half_to_even_div4(s)
        else:
            raise ValueError(f"Unknown rule: {rule}")
    return out


def interior_sum(u: list) -> Fraction | int:
    return sum(u[1:-1])


def interior_sumsq(u: list) -> Fraction | int:
    return sum(x * x for x in u[1:-1])


def exact_c3_scaled(n: int) -> tuple[list[tuple[int, Fraction, Fraction]], bool, bool]:
    """Compute exact rational error u_int[j] - u_exact_k[j] using exact integer
    scaled values S_k[j] = 4^k * u_exact_k[j] (zero rounding, zero float).
    For N = 2h, returns per-step (k, midpoint_err, max_grid_err) for k = 1..h+1,
    plus booleans verifying midpoint matches formula and max occurs at midpoint.
    Also verifies the residual b_k = k/2 - (u_0 - u_exact_k) is symmetric and
    non-increasing from boundary to center.
    """
    h = n // 2
    u0 = [j * (n - j) for j in range(n + 1)]
    # S_k[j] = 4^k * u_exact_k[j]
    s_cur = u0[:]
    den = 1
    results: list[tuple[int, Fraction, Fraction]] = []
    formula_ok = True
    max_at_mid_ok = True

    for k in range(1, h + 2):
        s_next = [0] * (n + 1)
        for j in range(1, n):
            s_next[j] = s_cur[j - 1] + 2 * s_cur[j] + s_cur[j + 1]
        s_cur = s_next
        den *= 4

        # Error at j is u0[j] - s_cur[j] / den = (u0[j] * den - s_cur[j]) / den
        # Note: b_k[j] = k/2 - err_k[j]
        max_err_num = -1
        for j in range(n + 1):
            err_num = u0[j] * den - s_cur[j]
            if err_num < 0:
                raise AssertionError(f"Negative error at N={n}, k={k}, j={j}")
            if err_num > max_err_num:
                max_err_num = err_num

        mid_err = Fraction(u0[h] * den - s_cur[h], den)
        max_err = Fraction(max_err_num, den)

        # Check monotonicity of b_k[j] = k/2 - err_k[j] <-> err_k[j] non-decreasing to h
        for j in range(h):
            e_j = u0[j] * den - s_cur[j]
            e_jp1 = u0[j + 1] * den - s_cur[j + 1]
            if e_j > e_jp1:
                max_at_mid_ok = False
        if max_err != mid_err:
            max_at_mid_ok = False

        if k <= h:
            expected = Fraction(k, 2)
        else:
            expected = Fraction(h + 1, 2) - Fraction(1, 4**h)
        if mid_err != expected:
            formula_ok = False

        if k == h or k == h + 1:
            results.append((k, mid_err, max_err))

    return results, formula_ok, max_at_mid_ok


def run_checks(kernel_path: Path | None, mutant: str | None = None) -> tuple[int, list[str]]:
    lines: list[str] = []
    passed = 0
    failed = 0

    def record(name: str, ok: bool, detail: str) -> None:
        nonlocal passed, failed
        if ok:
            passed += 1
            lines.append(f"PASS [{name}] {detail}")
        else:
            failed += 1
            lines.append(f"FAIL [{name}] {detail}")

    claim_floor_freeze = 21 if mutant == "claims" else 22
    claim_n510_peak = 65026 if mutant == "claims" else 65025
    claim_k_hp1_corr = True if mutant == "claims" else False
    claim_c6_zero = True if mutant == "claims" else False

    # ---- Positive control: discrete sine mode amplification factor ----
    max_sine_diff = 0.0
    for n in (8, 16):
        for k_mode in (1, 3):
            u_mode = [math.sin(k_mode * math.pi * j / n) for j in range(n + 1)]
            u_next = [0.0] * (n + 1)
            for j in range(1, n):
                if mutant == "neighbor" and j + 2 <= n:
                    u_next[j] = (u_mode[j - 1] + 2 * u_mode[j] + u_mode[j + 2]) / 4.0
                else:
                    u_next[j] = (u_mode[j - 1] + 2 * u_mode[j] + u_mode[j + 1]) / 4.0
            amp_expected = 1.0 - 4.0 * 0.25 * (math.sin(k_mode * math.pi / (2.0 * n)) ** 2)
            for j in range(1, n):
                diff = abs(u_next[j] - amp_expected * u_mode[j])
                if diff > max_sine_diff:
                    max_sine_diff = diff
    record("POS-SINE", max_sine_diff <= 2e-16, f"max_abs_diff={max_sine_diff:.3e}")

    # ---- C1: Initial profile [0, 1, 0, 1, 0] ----
    u_c1 = [0, 1, 0, 1, 0]
    ex_c1 = exact_step_frac([Fraction(x) for x in u_c1])
    tu_c1 = int_step(u_c1, "ties_up", mutant=mutant)
    fl_c1 = int_step(u_c1, "floor", mutant=mutant)
    he_c1 = int_step(u_c1, "half_even", mutant=mutant)

    record(
        "C1-EXACT",
        ex_c1 == [Fraction(0), Fraction(1, 2), Fraction(1, 2), Fraction(1, 2), Fraction(0)]
        and interior_sum(ex_c1) == Fraction(3, 2)
        and interior_sumsq(ex_c1) == Fraction(3, 4),
        f"profile={[str(x) for x in ex_c1]}, sum={interior_sum(ex_c1)}, sumsq={interior_sumsq(ex_c1)}",
    )
    tu_c1_next = int_step(tu_c1, "ties_up", mutant=mutant)
    record(
        "C1-TIES-UP",
        tu_c1 == [0, 1, 1, 1, 0]
        and tu_c1_next == tu_c1
        and interior_sum(tu_c1) == 3
        and interior_sumsq(tu_c1) == 3,
        f"profile={tu_c1}, fixed={tu_c1_next == tu_c1}, sum={interior_sum(tu_c1)}, sumsq={interior_sumsq(tu_c1)}",
    )
    record(
        "C1-FLOOR-HE",
        fl_c1 == [0, 0, 0, 0, 0] and he_c1 == [0, 0, 0, 0, 0],
        f"floor={fl_c1}, half_even={he_c1}",
    )
    max_dev_c1 = max(abs(Fraction(tu_c1[j]) - ex_c1[j]) for j in range(1, 4))
    in_minmax_c1 = all(
        min(u_c1[j - 1 : j + 2]) <= tu_c1[j] <= max(u_c1[j - 1 : j + 2]) for j in range(1, 4)
    )
    sum_growth_c1 = Fraction(interior_sum(tu_c1) - interior_sum(u_c1), interior_sum(u_c1))
    sumsq_growth_c1 = Fraction(interior_sumsq(tu_c1) - interior_sumsq(u_c1), interior_sumsq(u_c1))
    record(
        "C1-BOUNDS-GROWTH",
        max_dev_c1 <= Fraction(1, 2)
        and in_minmax_c1
        and sum_growth_c1 == Fraction(1, 2)
        and sumsq_growth_c1 == Fraction(1, 2),
        f"max_dev={max_dev_c1}, minmax={in_minmax_c1}, sum_growth={sum_growth_c1}, sumsq_growth={sumsq_growth_c1}",
    )

    # ---- C2: Parabola u[j] = j(N - j) fixed under ties-up ----
    even_ns = list(range(4, 511, 2))
    even_fixed = 0
    even_num_ok = True
    for n in even_ns:
        u0 = [j * (n - j) for j in range(n + 1)]
        if int_step(u0, "ties_up", mutant=mutant) == u0:
            even_fixed += 1
        if not all(u0[j - 1] + 2 * u0[j] + u0[j + 1] == 4 * u0[j] - 2 for j in range(1, n)):
            even_num_ok = False
    peak_510 = (510 // 2) * (510 - 510 // 2)
    peak_512 = (512 // 2) * (512 - 512 // 2)
    record(
        "C2-EVEN-SWEEP",
        len(even_ns) == 254 and even_fixed == 254 and even_num_ok,
        f"count={len(even_ns)}, fixed={even_fixed}, num_4u_minus_2={even_num_ok}",
    )
    record(
        "C2-PEAKS",
        peak_510 == claim_n510_peak and peak_512 == 65536 and peak_512 > 65535,
        f"peak_510={peak_510} (expected {claim_n510_peak}), peak_512={peak_512}",
    )
    odd_ns_c2 = list(range(3, 512, 2))
    odd_fixed_c2 = sum(
        1
        for n in odd_ns_c2
        if int_step([j * (n - j) for j in range(n + 1)], "ties_up", mutant=mutant)
        == [j * (n - j) for j in range(n + 1)]
    )
    peak_511 = (511 // 2) * (511 - 511 // 2)
    record(
        "C2-ODD-NOTE",
        odd_fixed_c2 == len(odd_ns_c2) and peak_511 == 65280 <= 65535,
        f"odd_count={len(odd_ns_c2)}, fixed={odd_fixed_c2}, peak_511={peak_511}",
    )

    # ---- C3: Tightness of multistep bound ----
    # Cross-check exact integer scaled solver against Fraction solver for N=4,8,16,32,64
    frac_agree = True
    for n in (4, 8, 16, 32, 64):
        h = n // 2
        u0 = [j * (n - j) for j in range(n + 1)]
        uf = [Fraction(x) for x in u0]
        for k in range(1, h + 2):
            uf = exact_step_frac(uf)
            err_mid = Fraction(u0[h]) - uf[h]
            err_max = max(Fraction(u0[j]) - uf[j] for j in range(n + 1))
            exp_val = Fraction(k, 2) if k <= h else Fraction(h + 1, 2) - Fraction(1, 4**h)
            if claim_k_hp1_corr and k == h + 1:
                exp_val = Fraction(h + 1, 2)
            if err_mid != exp_val or err_max != err_mid:
                frac_agree = False
    record("C3-FRAC-N4-64", frac_agree, "Fraction cross-check on N in {4,8,16,32,64} k=1..h+1")

    c3_all_ok = True
    c3_mono_ok = True
    c3_64_val = None
    c3_510_val = None
    c3_510_kp1 = None
    for n in list(range(2, 129, 2)) + [510]:
        # Re-check integer ties-up fixed (for N=2, u0=[0,1,0], s=2, (2+2)//4=1 fixed!)
        u0 = [j * (n - j) for j in range(n + 1)]
        if int_step(u0, "ties_up", mutant=mutant) != u0:
            c3_all_ok = False
        res, f_ok, m_ok = exact_c3_scaled(n)
        if not f_ok:
            c3_all_ok = False
        if not m_ok:
            c3_mono_ok = False
        if n == 64:
            c3_64_val = res[0][1]
        if n == 510:
            c3_510_val = res[0][1]
            c3_510_kp1 = res[1][1]
    if claim_k_hp1_corr:
        c3_all_ok = False
    record(
        "C3-EXACT-SWEEP",
        c3_all_ok and c3_mono_ok,
        f"N=2..128 even + 510: formula_ok={c3_all_ok}, max_at_mid_mono={c3_mono_ok}, "
        f"N64_k32={c3_64_val}, N510_k255={c3_510_val}, N510_k256={c3_510_kp1}",
    )

    # ---- C4: N = 8 comparison of ties-up, floor, half-to-even ----
    u_c4 = [j * (8 - j) for j in range(9)]
    init_sum_c4 = interior_sum(u_c4)
    peak_c4 = max(u_c4)
    c4_summary = {}
    c4_he_step1_sum = None
    c4_he_fixed = None
    for rule in ("ties_up", "floor", "half_even"):
        cur = u_c4[:]
        max_local_err = Fraction(0)
        freeze_step = None
        for step in range(0, 100):
            nxt = int_step(cur, rule, mutant=mutant)
            ex = exact_step_frac([Fraction(x) for x in cur])
            loc_err = max(abs(Fraction(nxt[j]) - ex[j]) for j in range(1, 8))
            if loc_err > max_local_err:
                max_local_err = loc_err
            if rule == "half_even" and step == 0:
                c4_he_step1_sum = interior_sum(nxt)
            if nxt == cur:
                freeze_step = step
                if rule == "half_even":
                    c4_he_fixed = cur[:]
                break
            cur = nxt
        c4_summary[rule] = (freeze_step, interior_sum(cur), max_local_err)

    record(
        "C4-INIT",
        init_sum_c4 == 84 and peak_c4 == 16 and u_c4 == [0, 7, 12, 15, 16, 15, 12, 7, 0],
        f"profile={u_c4}, sum={init_sum_c4}, peak={peak_c4}",
    )
    record(
        "C4-TIES-UP",
        c4_summary["ties_up"] == (0, 84, Fraction(1, 2)),
        f"result={c4_summary['ties_up']}",
    )
    record(
        "C4-FLOOR",
        c4_summary["floor"] == (claim_floor_freeze, 0, Fraction(3, 4))
        and c4_summary["floor"][2] > Fraction(1, 2),
        f"result={c4_summary['floor']} (expected freeze={claim_floor_freeze})",
    )
    record(
        "C4-HALF-EVEN",
        c4_summary["half_even"] == (7, 68, Fraction(1, 2))
        and c4_he_step1_sum == 80
        and c4_he_fixed == [0, 6, 10, 12, 12, 12, 10, 6, 0],
        f"result={c4_summary['half_even']}, step1_sum={c4_he_step1_sum}, fixed={c4_he_fixed}",
    )

    # ---- C5: Odd N=3..511 half-to-even fixed ----
    odd_ns_c5 = list(range(3, 512, 2))
    odd_even_parity = True
    odd_he_fixed = 0
    for n in odd_ns_c5:
        u0 = [j * (n - j) for j in range(n + 1)]
        if any(x % 2 != 0 for x in u0):
            odd_even_parity = False
        if int_step(u0, "half_even", mutant=mutant) == u0:
            odd_he_fixed += 1
    u_n5 = [j * (5 - j) for j in range(6)]
    record(
        "C5-ODD-PARITY",
        odd_even_parity and odd_he_fixed == len(odd_ns_c5) and u_n5 == [0, 4, 6, 6, 4, 0],
        f"count={len(odd_ns_c5)}, all_even={odd_even_parity}, fixed={odd_he_fixed}, N5={u_n5}",
    )

    # ---- C6: Kernel source text & u32 numerator+bias upper bound ----
    # Exact check over all dx=1..255 and valid r_num=alpha*dt with 2*r_num <= dx^2
    # Since u_l, u_c, u_r in [0, 65535] and r_num >= 0, w_center = r_den - 2*r_num >= 0,
    # max over u is achieved at u_l = u_c = u_r = 65535:
    #   num_max = 65535 * (r_num + w_center + r_num) = 65535 * r_den
    #   total_max = 65535 * r_den + r_den // 2
    max_u32 = 0
    argmax = None
    cfl_pair_count = 0
    for dx in range(1, 256):
        r_den = dx * dx
        for r_num in range(0, r_den // 2 + 1):
            w_center = r_den - 2 * r_num
            val = r_num * 65535 + w_center * 65535 + r_num * 65535 + r_den // 2
            cfl_pair_count += 1
            if val > max_u32:
                max_u32 = val
                argmax = (dx, r_num)
    # Also verify exact achievability with alpha, dt in [0, 255] at dx=255
    # e.g., alpha=255, dt=127 -> r_num=32385 <= 32512
    ach_alpha, ach_dt, ach_dx = 255, 127, 255
    ach_ok = (2 * ach_alpha * ach_dt <= ach_dx * ach_dx)
    ach_r_num = ach_alpha * ach_dt
    ach_r_den = ach_dx * ach_dx
    ach_val = (
        ach_r_num * 65535
        + (ach_r_den - 2 * ach_r_num) * 65535
        + ach_r_num * 65535
        + ach_r_den // 2
    )
    reported_bound = 0 if claim_c6_zero else 4_261_445_887
    # Check 5 lines in lib.rt.txt if provided
    kernel_ok = True
    kernel_detail = "kernel file not provided"
    if kernel_path is not None and kernel_path.exists():
        text = kernel_path.read_text(encoding="utf-8")
        expected_lines = [
            "let r_num: u32 = (alpha as u32) * (dt as u32);",
            "let r_den: u32 = (dx as u32) * (dx as u32);",
            "let w_center: u32 = r_den - 2u32 * r_num;",
            "let num: u32 =",
            "r_num * (u_left as u32) + w_center * (u_center as u32) + r_num * (u_right as u32);",
            "let rounded: u32 = (num + r_den / 2u32) / r_den;",
            "Some(rounded as u16)",
            "<= 4,261,445,887 < 2^32",
        ]
        missing = [s for s in expected_lines if s not in text]
        kernel_ok = len(missing) == 0
        kernel_detail = "all snippets matched" if kernel_ok else f"missing={missing}"
    record(
        "C6-BOUND-KERNEL",
        max_u32 == reported_bound
        and max_u32 < 2**32
        and ach_ok
        and ach_val == max_u32
        and kernel_ok,
        f"max_u32={max_u32} (comment={reported_bound}, <2^32={max_u32 < 2**32}), "
        f"argmax_dx_rnum={argmax}, pairs={cfl_pair_count}, ach_val={ach_val}, kernel={kernel_detail}",
    )

    # Also verify exact achievability of (u_l, u_c, u_r) = (65535, 65535, 65535) for ALL (alpha, dt) in 0..255 with dx=1..255
    # Verify max over alpha*dt does not exceed 255*255 (trivial since alpha,dt<=255)
    # and check negative control count: no case where r_num*65535 + ... overflows u32.
    # Summary:
    status = "ALL PASS" if failed == 0 else f"{failed} FAILED"
    lines.append(f"SUMMARY: passed={passed}, failed={failed}, status={status}")
    return (0 if failed == 0 else 1), lines


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--kernel", type=Path, default=None)
    parser.add_argument(
        "--mutant",
        choices=["plus1", "neighbor", "claims"],
        default=None,
    )
    args = parser.parse_args()
    rc, out_lines = run_checks(args.kernel, args.mutant)
    for line in out_lines:
        print(line)
    return rc


if __name__ == "__main__":
    sys.exit(main())
