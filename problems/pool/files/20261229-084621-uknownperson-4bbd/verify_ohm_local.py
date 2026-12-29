#!/usr/bin/env python3
"""Independent verification script for legacy-fda95f8a38c8 (Ohm 1827 local voltage relation).

Does NOT import or run any code from the original record or external repos.
Uses only Python standard library exact integer and Fraction arithmetic.
"""
from __future__ import annotations

import json
import random
from fractions import Fraction
from math import ceil, floor


def round_half_up(x: Fraction) -> int:
    return floor(x + Fraction(1, 2))


def round_half_even(x: Fraction) -> int:
    return round(x)


def ref_voltage(i: int, r: int) -> int:
    if isinstance(i, bool) or isinstance(r, bool) or not isinstance(i, int) or not isinstance(r, int):
        raise ValueError("inputs must be exact ints")
    if not (0 <= i <= 255) or not (0 <= r <= 65535):
        raise ValueError("out of u8 x u16 range")
    return i * r


def ohm_profile(segments: list[tuple[Fraction, Fraction]]) -> dict:
    """Compute u(y) = (A/L)*y - O + c across ordered (tension, reduced_length) segments."""
    total_A = sum((s for s, _ in segments), Fraction(0))
    total_L = sum((lam for _, lam in segments), Fraction(0))
    if total_L == 0:
        raise ZeroDivisionError("L = 0")
    S = total_A / total_L
    y = Fraction(0)
    O = Fraction(0)
    deltas = []
    for s, lam in segments:
        u_start = S * y - O
        O += s
        y += lam
        u_end = S * y - O
        du = u_end - u_start
        assert du == S * lam - s
        deltas.append({"tension": str(s), "lambda": str(lam), "du": str(du), "S_lambda": str(S * lam)})
    closure = S * total_L - total_A
    return {"A": str(total_A), "L": str(total_L), "S": str(S), "closure": str(closure), "segments": deltas}


def check_widths_and_bounds() -> dict:
    # Exact analytical & boundary checks (no 16M brute-force loop needed for pure Nat multiplication)
    max_u8_u16 = 255 * 65535
    u32_max = (1 << 32) - 1
    u16_sq = 65535 * 65535
    circuit_max = 255 * (255 + 255)

    # First u16 wraparound (i, r) in lexicographic order
    first_u16_wrap = None
    for i in range(256):
        if i == 0:
            continue
        r_min = (65536 + i - 1) // i
        if r_min <= 65535:
            first_u16_wrap = [i, r_min, i * r_min, (i * r_min) % 65536]
            break

    # First u8 narrowing of r (i, r) in lexicographic order
    first_r_u8_narrow = None
    for i in range(1, 256):
        first_r_u8_narrow = [i, 256, i * 256, i * (256 % 256)]
        break

    # Check domain rejections on reference contract
    rejected = 0
    for args in ((256, 0), (0, 65536), (-1, 0), (0, -1), (1.0, 1), (True, 1)):
        try:
            ref_voltage(*args)
        except ValueError:
            rejected += 1

    # Spot-check boundary & random pairs against pure Nat multiplication
    rng = random.Random(20261229)
    pairs = [(0, 0), (0, 65535), (255, 0), (255, 65535), (1, 256), (2, 32768)]
    pairs += [(rng.randint(0, 255), rng.randint(0, 65535)) for _ in range(5000)]
    mismatch = sum(ref_voltage(i, r) != i * r for i, r in pairs)

    return {
        "max_u8_u16": max_u8_u16,
        "u32_max": u32_max,
        "fits_u32": max_u8_u16 <= u32_max,
        "u16_x_u16_max": u16_sq,
        "u16_x_u16_margin": u32_max - u16_sq,
        "series_max_r": 255 + 255,
        "circuit_max_V": circuit_max,
        "first_u16_wrap": first_u16_wrap,
        "first_r_u8_narrow": first_r_u8_narrow,
        "rejected_out_of_domain": rejected,
        "sampled_pairs": len(pairs),
        "mismatch": mismatch,
    }


def check_rounding_and_controls() -> dict:
    # 1. Exact grid [0, 10] x [0, 20] step 1/10 (20301 points)
    abs_violations = 0
    rel_violations = 0
    worst_abs = Fraction(0)
    worst_abs_at = None
    worst_rel = Fraction(0)
    worst_rel_at = None
    for a in range(101):
        i = Fraction(a, 10)
        ih = round_half_up(i)
        for b in range(201):
            r = Fraction(b, 10)
            rh = round_half_up(r)
            true_v = i * r
            est_v = ih * rh
            abs_err = abs(true_v - est_v)
            if abs_err > Fraction(ih + rh, 2) + Fraction(1, 4):
                abs_violations += 1
            if abs_err > worst_abs:
                worst_abs = abs_err
                worst_abs_at = [str(i), str(r), ih, rh, str(true_v), est_v]
            if true_v > 0:
                rel_err = abs_err / true_v
                if rel_err > 3:
                    rel_violations += 1
                if rel_err > worst_rel:
                    worst_rel = rel_err
                    worst_rel_at = [str(i), str(r), ih, rh, str(true_v), est_v]

    # 2. Independent seeded random rational points near half-integers and small positive values
    rng = random.Random(18271841)
    rand_abs_viol = 0
    rand_rel_viol = 0
    for _ in range(5000):
        i = Fraction(rng.randint(0, 25500), 100)
        r = Fraction(rng.randint(0, 655350), 10)
        ih, rh = round_half_up(i), round_half_up(r)
        true_v = i * r
        est_v = ih * rh
        if abs(true_v - est_v) > Fraction(ih + rh, 2) + Fraction(1, 4):
            rand_abs_viol += 1
        if true_v > 0 and abs(true_v - est_v) / true_v > 3:
            rand_rel_viol += 1

    # 3. Exact boundary points
    half_half_rel = abs(round_half_up(Fraction(1, 2)) * round_half_up(Fraction(1, 2)) - Fraction(1, 4)) / Fraction(1, 4)
    p04_1000_est = round_half_up(Fraction(2, 5)) * 1000
    p04_1000_rel = abs(p04_1000_est - 400) / Fraction(400)

    # 4. Negative controls (wrong rounding modes violate the round-half-up bounds)
    # 4a. Truncation (floor): i = 9.9, r = 19.9 -> ih=9, rh=19, abs_err = 26.01 > (9+19)/2 + 1/4 = 14.25
    ti, tr = Fraction(99, 10), Fraction(199, 10)
    tih, trh = floor(ti), floor(tr)
    trunc_abs_err = abs(ti * tr - tih * trh)
    trunc_half_up_bound = Fraction(tih + trh, 2) + Fraction(1, 4)

    # 4b. Ceiling (ceil): i = 1/100, r = 1/100 -> est=1, true=1/10000, rel_err=9999 > 3
    ci, cr = Fraction(1, 100), Fraction(1, 100)
    ceil_rel_err = abs(ceil(ci) * ceil(cr) - ci * cr) / (ci * cr)

    # 4c. Compare round_half_even at (0.5, 0.5)
    he_05_05 = round_half_even(Fraction(1, 2)) * round_half_even(Fraction(1, 2))

    # 5. Series composed grid [0, 10]^3 step 1/4 (68921 points) — verify bound analytically & on random + grid
    vals = [Fraction(k, 4) for k in range(41)]
    comp_violations = 0
    comp_worst = Fraction(0)
    for i in vals:
        ih = round_half_up(i)
        for r1 in vals:
            rh1 = round_half_up(r1)
            for r2 in vals:
                rh = rh1 + round_half_up(r2)
                err = abs(i * (r1 + r2) - ih * rh)
                if err > ih + Fraction(rh, 2) + Fraction(1, 2):
                    comp_violations += 1
                if err > comp_worst:
                    comp_worst = err

    return {
        "grid_points": 101 * 201,
        "abs_bound_violations": abs_violations,
        "rel_bound_violations": rel_violations,
        "worst_abs_error_V": str(worst_abs),
        "worst_abs_at": worst_abs_at,
        "worst_rel_error": str(worst_rel),
        "worst_rel_at": worst_rel_at,
        "random_trials": 5000,
        "random_abs_violations": rand_abs_viol,
        "random_rel_violations": rand_rel_viol,
        "tight_0.5_0.5_rel": str(half_half_rel),
        "case_0.4_1000": {"est": p04_1000_est, "rel": str(p04_1000_rel)},
        "negative_control_floor_violates_abs_bound": {
            "i": str(ti), "r": str(tr), "abs_err": str(trunc_abs_err),
            "half_up_bound": str(trunc_half_up_bound), "exceeds": trunc_abs_err > trunc_half_up_bound
        },
        "negative_control_ceil_violates_rel_bound": {
            "i": str(ci), "r": str(cr), "rel_err": str(ceil_rel_err), "exceeds_3": ceil_rel_err > 3
        },
        "round_half_even_at_0.5_0.5": he_05_05,
        "series_grid_points": 41 ** 3,
        "series_bound_violations": comp_violations,
        "series_worst_abs_error_V": str(comp_worst),
    }


def check_ohm_and_nonohmic() -> dict:
    c3a = ohm_profile([(Fraction(10), Fraction(1)), (Fraction(0), Fraction(4))])
    c3b = ohm_profile([
        (Fraction(3), Fraction(2)),
        (Fraction(0), Fraction(5)),
        (Fraction(4), Fraction(1)),
        (Fraction(0), Fraction(7)),
    ])
    c6 = ohm_profile([(Fraction(5), Fraction(1)), (Fraction(-5), Fraction(1)), (Fraction(10), Fraction(3))])
    net_zero_first_two_du = Fraction(c6["segments"][0]["du"]) + Fraction(c6["segments"][1]["du"])
    net_zero_S_lam = Fraction(c6["S"]) * 2

    # Independent seeded random 5-segment circuit check
    rng = random.Random(42)
    rand_ok = True
    for _ in range(200):
        segs = [(Fraction(rng.randint(-10, 10)), Fraction(rng.randint(1, 10))) for _ in range(5)]
        prof = ohm_profile(segs)
        if Fraction(prof["closure"]) != 0:
            rand_ok = False
        S = Fraction(prof["S"])
        for row in prof["segments"]:
            if Fraction(row["du"]) != S * Fraction(row["lambda"]) - Fraction(row["tension"]):
                rand_ok = False

    # L = 0 negative control
    try:
        ohm_profile([(Fraction(10), Fraction(0))])
        l_zero = "defined"
    except ZeroDivisionError:
        l_zero = "ZeroDivisionError"

    # Non-ohmic V = I^2 at I = 1, 2, 3
    pts = [(1, 1), (2, 4), (3, 9)]
    chords = [str(Fraction(v, i)) for i, v in pts]
    fit_r = [r for r in range(65536) if all(i * r == v for i, v in pts)]

    return {
        "c3_battery_load": c3a,
        "c3_four_segment": c3b,
        "c6_net_zero_jump": {
            "profile": c6,
            "first_two_du_sum": str(net_zero_first_two_du),
            "S_times_2": str(net_zero_S_lam),
            "matches_passive_formula": net_zero_first_two_du == net_zero_S_lam,
        },
        "random_200_circuits_ok": rand_ok,
        "L_zero": l_zero,
        "nonohmic_chords": chords,
        "nonohmic_single_int_r": fit_r,
    }


def main() -> None:
    report = {
        "widths": check_widths_and_bounds(),
        "rounding": check_rounding_and_controls(),
        "ohm_and_nonohmic": check_ohm_and_nonohmic(),
    }
    print(json.dumps(report, indent=2, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
