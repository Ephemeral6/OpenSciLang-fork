#!/usr/bin/env python3
"""Independent verification script for legacy-fe8e5f3f3f5b (Newton Corollary I Rattle/AnTT kernel).

Does NOT execute any author code. Performs:
1. Exact multivariate polynomial identity proofs over Z (no sympy needed).
2. Exhaustive integer checks over [-6, 6]^4 (28,561 tuples) and drift biconditional checks (with t=0 negative control).
3. Exact i16 corner-extrema range & i32 overflow boundary analysis for all 7 functions.
4. Explicit i16 counterexample checks for all 5 described semantic mutants.
5. Optional read-only integrity check of downloaded evidence bundle (SHA256SUMS, zero axioms, anti-cheating spec).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

Poly = dict[tuple[tuple[str, int], ...], int]


def p_const(c: int) -> Poly:
    return {(): c} if c != 0 else {}


def p_var(name: str) -> Poly:
    return {((name, 1),): 1}


def p_add(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for k, v in b.items():
        nv = out.get(k, 0) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def p_neg(a: Poly) -> Poly:
    return {k: -v for k, v in a.items()}


def p_sub(a: Poly, b: Poly) -> Poly:
    return p_add(a, p_neg(b))


def p_mul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            d = dict(k1)
            for var, exp in k2:
                d[var] = d.get(var, 0) + exp
            key = tuple(sorted(d.items()))
            nv = out.get(key, 0) + v1 * v2
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
    return out


def check_polynomial_identities() -> dict:
    vx, vy, wx, wy = map(p_var, ("vx", "vy", "wx", "wy"))
    ax, ay, bx, by, cx, cy = map(p_var, ("ax", "ay", "bx", "by", "cx", "cy"))
    u, a, b, t = map(p_var, ("u", "a", "b", "t"))

    nv = p_add(p_mul(vx, vx), p_mul(vy, vy))
    nw = p_add(p_mul(wx, wx), p_mul(wy, wy))
    rx, ry = p_add(vx, wx), p_add(vy, wy)
    dx, dy = p_sub(vx, wx), p_sub(vy, wy)
    nr = p_add(p_mul(rx, rx), p_mul(ry, ry))
    nd = p_add(p_mul(dx, dx), p_mul(dy, dy))
    dot = p_add(p_mul(vx, wx), p_mul(vy, wy))
    cross = p_sub(p_mul(vx, wy), p_mul(vy, wx))

    # D = B + C - A => D - A = (B - A) + (C - A)
    par_dx = p_sub(p_add(bx, cx), ax)
    par_dy = p_sub(p_add(by, cy), ay)
    shift_x_ok = p_sub(p_sub(par_dx, ax), p_add(p_sub(bx, ax), p_sub(cx, ax))) == {}
    shift_y_ok = p_sub(p_sub(par_dy, ay), p_add(p_sub(by, ay), p_sub(cy, ay))) == {}

    law_of_cosines_ok = p_sub(nr, p_add(p_add(nv, nw), p_mul(p_const(2), dot))) == {}
    diff_expand_ok = p_sub(nd, p_sub(p_add(nv, nw), p_mul(p_const(2), dot))) == {}
    parallelogram_law_ok = p_sub(p_add(nr, nd), p_mul(p_const(2), p_add(nv, nw))) == {}
    lagrange_ok = p_sub(p_mul(nv, nw), p_add(p_mul(dot, dot), p_mul(cross, cross))) == {}

    side_a = p_mul(t, p_add(u, a))
    side_b = p_mul(t, p_add(u, b))
    joint = p_mul(t, p_add(p_add(u, a), b))
    drift_gap_ok = p_sub(p_add(side_a, side_b), p_add(joint, p_mul(t, u))) == {}

    return {
        "parallelogram_vertex_shift_x": shift_x_ok,
        "parallelogram_vertex_shift_y": shift_y_ok,
        "resultant_norm_sq_expand": law_of_cosines_ok,
        "diff_norm_sq_expand": diff_expand_ok,
        "parallelogram_law": parallelogram_law_ok,
        "lagrange_identity": lagrange_ok,
        "initial_drift_gap": drift_gap_ok,
    }


def check_exhaustive_and_witnesses() -> dict:
    pythag_fail = 0
    cs_fail = 0
    strict_cs_fail = 0
    count = 0
    for vx in range(-6, 7):
        for vy in range(-6, 7):
            nv = vx * vx + vy * vy
            for wx in range(-6, 7):
                for wy in range(-6, 7):
                    count += 1
                    nw = wx * wx + wy * wy
                    nr = (vx + wx) ** 2 + (vy + wy) ** 2
                    dt = vx * wx + vy * wy
                    cr = vx * wy - vy * wx
                    if (nr == nv + nw) != (dt == 0):
                        pythag_fail += 1
                    if dt * dt > nv * nw:
                        cs_fail += 1
                    if cr != 0 and dt * dt >= nv * nw:
                        strict_cs_fail += 1

    drift_fail = 0
    drift_trials = 0
    for u in range(-2, 3):
        for a in range(-2, 3):
            for b in range(-2, 3):
                for t in (-2, -1, 1, 2):
                    drift_trials += 1
                    lhs = t * (u + a) + t * (u + b)
                    rhs = t * (u + a + b)
                    if lhs != rhs + t * u or ((lhs == rhs) != (u == 0)):
                        drift_fail += 1

    # Negative control: t = 0 breaks the iff (u = 1 still satisfies lhs == rhs)
    t_zero_breaks_iff = (0 * (1 + 2) + 0 * (1 + 3) == 0 * (1 + 2 + 3)) and (1 != 0)

    # Scalar sum overestimate witness & opposing/oblique witnesses
    w_345_res = (3 + 0) ** 2 + (0 + 4) ** 2
    w_345_scalar_sq = (3 + 4) ** 2
    w_oblique_res = (3 + 2) ** 2 + (0 + 2) ** 2
    w_oblique_sum_sq = (3 * 3 + 0 * 0) + (2 * 2 + 2 * 2)
    w_opposing_res = (3 - 3) ** 2 + 0
    w_opposing_scalar_sq = (3 + 3) ** 2

    return {
        "grid_count_m6_to_6": count,
        "pythagoras_iff_failures": pythag_fail,
        "cauchy_schwarz_failures": cs_fail,
        "strict_noncollinear_cs_failures": strict_cs_fail,
        "drift_trials": drift_trials,
        "drift_failures": drift_fail,
        "negative_control_t_zero_breaks_iff": t_zero_breaks_iff,
        "witness_3_4_5": {"res_sq": w_345_res, "scalar_sum_sq": w_345_scalar_sq, "strict_lt": w_345_res < w_345_scalar_sq},
        "witness_oblique": {"res_sq": w_oblique_res, "sum_of_sq": w_oblique_sum_sq, "neq": w_oblique_res != w_oblique_sum_sq},
        "witness_opposing": {"res_sq": w_opposing_res, "scalar_sum_sq": w_opposing_scalar_sq, "strict_lt": w_opposing_res < w_opposing_scalar_sq},
    }


def check_i16_ranges_and_mutants() -> dict:
    lo, hi = -32768, 32767
    corners = [lo, hi]
    i32_min, i32_max = -(1 << 31), (1 << 31) - 1
    i64_min, i64_max = -(1 << 63), (1 << 63) - 1

    res_comp = [v + w for v in corners for w in corners]
    norm_vals = [x * x + y * y for x in (lo, 0, hi) for y in (lo, 0, hi)]
    dot_vals = [vx * wx + vy * wy for vx in corners for vy in corners for wx in corners for wy in corners]
    cross_vals = [vx * wy - vy * wx for vx in corners for vy in corners for wx in corners for wy in corners]
    res_norm_vals = [(vx + wx) ** 2 + (vy + wy) ** 2 for vx in (lo, 0, hi) for vy in (lo, 0, hi) for wx in (lo, 0, hi) for wy in (lo, 0, hi)]

    # Verify every mutant diverges on an explicit i16 input
    mutants = {
        "drop_y_component": {"input": [0, 1], "spec": 0**2 + 1**2, "mutant": 0**2},
        "drop_cross_term": {"input": [1, 0, 1, 0], "spec": (1 + 1) ** 2, "mutant": 1 + 1},
        "wrong_dot_sign": {"input": [1, 0, 1, 0], "spec": (1 + 1) ** 2, "mutant": 1 + 1 - 2 * 1},
        "scalar_sum_conflation": {
            "input": [3, 0, 0, 4],
            "spec": (3 + 0) ** 2 + (0 + 4) ** 2,
            "mutant": 9 + 16 + 2 * (3 * 4 + 0 * 0),
        },
        "i32_overflow_narrow": {
            "input": [lo, lo],
            "spec": lo * lo + lo * lo,
            "i32_max": i32_max,
            "exceeds_i32_by": (lo * lo + lo * lo) - i32_max,
        },
    }
    return {
        "resultant_component_range": [min(res_comp), max(res_comp)],
        "resultant_component_fits_i32": i32_min <= min(res_comp) and max(res_comp) <= i32_max,
        "norm_sq_range": [min(norm_vals), max(norm_vals)],
        "norm_sq_overflows_i32_by": max(norm_vals) - i32_max,
        "dot_range": [min(dot_vals), max(dot_vals)],
        "dot_overflows_i32_by": max(dot_vals) - i32_max,
        "cross_range": [min(cross_vals), max(cross_vals)],
        "cross_fits_i32": i32_min <= min(cross_vals) and max(cross_vals) <= i32_max,
        "resultant_norm_sq_max": max(res_norm_vals),
        "resultant_norm_sq_fits_i64": max(res_norm_vals) <= i64_max,
        "mutants": mutants,
    }


def check_evidence_bundle(kernel_dir: Path, ev_dir: Path) -> dict:
    # 1. Verify all SHA256SUMS entries
    sha_ok = 0
    sha_bad = []
    for line in (ev_dir / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        expected, rel = line.split("  ", 1)
        actual = hashlib.sha256((ev_dir / rel).read_bytes()).hexdigest()
        if actual == expected:
            sha_ok += 1
        else:
            sha_bad.append(rel)

    # 2. Check receipt input hashes against kernel files
    receipt = json.loads((ev_dir / "receipt.json").read_text(encoding="utf-8"))
    input_matches = {}
    for rel, expected in receipt["inputs_sha256"].items():
        actual = hashlib.sha256((kernel_dir / rel).read_bytes()).hexdigest()
        input_matches[rel] = actual == expected

    # 3. Zero axiom / postulate tokens in non-comment lines & no pre-expanded 2*dot in specs
    axiom_hits = {}
    for rel in ("specs/Lib.antt", "proofs/Lib.antt"):
        text = (kernel_dir / rel).read_text(encoding="utf-8")
        code = "\n".join(line.split("--", 1)[0] for line in text.splitlines())
        axiom_hits[rel] = len(re.findall(r"\b(postulate|axiom)\b", code))
    spec_code = "\n".join(
        line.split("--", 1)[0]
        for line in (kernel_dir / "specs/Lib.antt").read_text(encoding="utf-8").splitlines()
    )
    proof_text = (kernel_dir / "proofs/Lib.antt").read_text(encoding="utf-8")
    expected_theorems = [
        "parallelogram_vertex_shift_x",
        "parallelogram_vertex_shift_y",
        "resultant_norm_sq_expand",
        "diff_norm_sq_expand",
        "parallelogram_law",
        "pythagoras_iff_orthogonal",
        "lagrange_identity",
        "cauchy_schwarz_le",
        "cauchy_schwarz_strict_noncollinear",
        "scalar_sum_ge_resultant",
        "scalar_sum_strictly_exceeds_noncollinear",
        "witness_3_4_5",
        "witness_oblique_29_ne_17",
        "witness_opposing_cancellation",
        "initial_drift_gap",
        "initial_rest_iff_parallelogram",
        "prod_i16_bound",
    ]
    missing_theorems = [t for t in expected_theorems if not re.search(rf"\b{re.escape(t)}\b", proof_text)]

    # 4. Report status & mutant exit codes
    report = json.loads((ev_dir / "report.json").read_text(encoding="utf-8"))
    mutant_exits = {m: report["mutants"][m]["exit_code"] for m in report["all_mutants"]}
    return {
        "sha256sums_ok": sha_ok,
        "sha256sums_bad": sha_bad,
        "receipt_input_matches": input_matches,
        "axiom_or_postulate_hits": axiom_hits,
        "spec_has_preexpanded_2_dot": "pos 2 *ℤ dot" in spec_code,
        "missing_theorems": missing_theorems,
        "report_status": report["status"],
        "positive_exit_code": report["positive"]["exit_code"],
        "mutant_exit_codes": mutant_exits,
        "compiler_sha256": receipt["compiler_sha256"],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--kernel-dir", type=Path)
    ap.add_argument("--evidence-dir", type=Path)
    args = ap.parse_args()

    out = {
        "polynomial_identities": check_polynomial_identities(),
        "exhaustive_and_witnesses": check_exhaustive_and_witnesses(),
        "i16_ranges_and_mutants": check_i16_ranges_and_mutants(),
    }
    if args.kernel_dir and args.evidence_dir:
        out["evidence_bundle_audit"] = check_evidence_bundle(args.kernel_dir, args.evidence_dir)
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
