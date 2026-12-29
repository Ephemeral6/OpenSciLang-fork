#!/usr/bin/env python3
"""Independent static & exact-arithmetic verification of 20261226-142502-gavinnull-19fa.

NOTE: Lean/elan is NOT installed locally, so this script does NOT compile Lean.
It independently checks (without running author's gen.py or ctrl.py):
1. Static scan of all .lean files (with comments stripped) for forbidden keywords
   (sorry, admit, axiom, native_decide, implemented_by, extern, unsafe, partial, opaque).
2. Exact equality of den80, pc80, qc80 in LJ80/Data.lean with lj-fixed-80/lower.json.
3. Exact value of orig qc80 0 / (2 den80) and both Bound.lean inequalities.
4. Independent exact derivation of bigQ80(Y) from the Laplace sine integral and
   term-by-term comparison against bigQlit (89 coefficients).
5. Continuity and exact integer Descartes/Mobius positivity check of every segment
   in LJ80/Cuts.lean (plus final [c_last, inf)), control_P/control_Q, necessity of
   all 82 interior cuts, and positive/negative controls.
"""

from __future__ import annotations

import json
import math
import re
import time
from fractions import Fraction
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[4]
PKG_DIR = REPO_ROOT / "problems/crystals/files/20261226-142502-gavinnull-19fa"
LOWER_JSON = REPO_ROOT / "problems/crystals/files/lj-fixed-80/lower.json"
BASELINE_JSON = REPO_ROOT / "problems/crystals/files/crystal-baseline/lower-bound-9.1773.json"


def strip_lean_comments(text: str) -> str:
    # Remove nested /- ... -/ block comments and -- line comments
    out = []
    i = 0
    n = len(text)
    depth = 0
    while i < n:
        if depth == 0 and text[i : i + 2] == "--":
            j = text.find("\n", i)
            i = n if j == -1 else j
            continue
        if text[i : i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0 and text[i : i + 2] == "-/":
            depth -= 1
            i += 2
            continue
        if depth == 0:
            out.append(text[i])
        i += 1
    return "".join(out)


def static_lean_scan() -> None:
    print("=== 1. Static Lean source scan ===")
    lean_files = sorted(PKG_DIR.rglob("*.lean"))
    assert lean_files, "No .lean files found"
    forbidden = [
        "sorry", "admit", "axiom", "native_decide", "implemented_by",
        "extern", "unsafe", "partial", "opaque",
    ]
    pat = re.compile(r"\b(" + "|".join(forbidden) + r")\b")
    hits = []
    for path in lean_files:
        raw = path.read_text(encoding="utf-8")
        clean = strip_lean_comments(raw)
        for m in pat.finditer(clean):
            hits.append((path.relative_to(PKG_DIR).as_posix(), m.group(0)))
    print(f"Scanned {len(lean_files)} .lean files (comments stripped); forbidden hits: {len(hits)}")
    if hits:
        for f, kw in hits:
            print(f"  HIT: {f}: {kw}")
    assert not hits, f"Forbidden keywords found: {hits}"

    # Verify CheckP0..3 and CheckQ0..11 start endpoints match previous segment end & use decide +kernel
    cuts_txt = (PKG_DIR / "LJ80/Cuts.lean").read_text(encoding="utf-8")
    for prefix, count, pname in [("P", 4, "pc80"), ("Q", 12, "bigQlit")]:
        expected_start = (0, 1)
        for i in range(count):
            seg = parse_cuts(cuts_txt, f"cuts{prefix}{i}")
            assert seg, f"cuts{prefix}{i} empty"
            txt = (PKG_DIR / f"LJ80/Check{prefix}{i}.lean").read_text(encoding="utf-8")
            assert "decide +kernel" in txt
            fn = "check" if i == count - 1 else "checkTo"
            pat_str = rf"{fn}\s+{pname}\s+{expected_start[0]}\s+{expected_start[1]}\s+cuts{prefix}{i}\s*=\s*true"
            assert re.search(pat_str, txt), f"Check{prefix}{i}.lean mismatch for {pat_str}"
            expected_start = seg[-1]
    print("All 16 CheckP/CheckQ modules verified: exact endpoint continuity + `decide +kernel`.")

    # Verify Audit.lean statement matches V(r)=r^-12 - 2 r^-6, once per pair
    audit = (PKG_DIR / "LJ80/Audit.lean").read_text(encoding="utf-8")
    assert "lennard_jones_stability_80" in audit
    assert "9.131675567" in audit
    assert "Finset.Ioi i" in audit
    assert "1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6" in audit
    assert "Function.Injective x" in audit
    print("Audit.lean theorem signature checked (all N distinct points, once per pair, -(9.131675567)*N).")
    print()


def parse_int_list(text: str, name: str) -> list[int]:
    m = re.search(rf"def {name}\s*:\s*List\s*ℤ\s*:=\s*\[(.*?)\]", text, re.S)
    assert m, f"Could not parse {name}"
    body = m.group(1).strip()
    if not body:
        return []
    return [int(tok.strip()) for tok in body.split(",") if tok.strip()]


def parse_def_int(text: str, name: str) -> int:
    m = re.search(rf"def {name}\s*:\s*ℤ\s*:=\s*(-?\d+)", text)
    assert m, f"Could not parse {name}"
    return int(m.group(1))


def parse_cuts(text: str, name: str) -> list[tuple[int, int]]:
    m = re.search(rf"def {name}\s*:\s*List\s*\(ℤ × ℤ\)\s*:=\s*\[(.*?)\]", text, re.S)
    assert m, f"Could not parse {name}"
    return [(int(a), int(b)) for a, b in re.findall(r"\((-?\d+)\s*,\s*(-?\d+)\)", m.group(1))]


def poly_add(a: list[int], b: list[int]) -> list[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i, x in enumerate(a):
        res[i] += x
    for i, x in enumerate(b):
        res[i] += x
    return res


def poly_mul(a: list[int], b: list[int]) -> list[int]:
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                res[i + j] += x * y
    return res


def poly_pow(a: list[int], k: int) -> list[int]:
    res = [1]
    base = a
    e = k
    while e > 0:
        if e & 1:
            res = poly_mul(res, base)
        e >>= 1
        if e:
            base = poly_mul(base, base)
    return res


def poly_trim(a: list[int]) -> list[int]:
    while a and a[-1] == 0:
        a.pop()
    return a


def taylor_shift_int(coeffs: list[int], c: int) -> list[int]:
    """Compute coeffs of p(x + c) in O(d^2) integer ops via Ruffini/Horner."""
    a = list(coeffs)
    n = len(a)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            a[j] += c * a[j + 1]
    return a


def mobius_all_nonneg(coeffs: list[int], a_num: int, a_den: int,
                      b_num: int | None = None, b_den: int | None = None) -> bool:
    """Exact O(d^2) integer nonnegativity test on [a, b] or [a, +inf).

    Uses p(a + (b-a)/(1+s)) * (1+s)^d (Bernstein/Vincent/Descartes equivalent):
    1. Set D = lcm(a_den, b_den), A = a_num*(D//a_den), B = b_num*(D//b_den).
    2. q1(u) = D^d * p((A + u)/D): scale coeffs[i] by D^(d-i), shift by A.
    3. q2(y) = q1((B - A)*y): scale q1[i] by (B - A)^i.
    4. q3(s) = (1+s)^d * q2(1/(1+s)): reverse q2, shift by 1.
    Returns True iff all coefficients of q3 are >= 0.
    For [a, +inf), returns True iff all coefficients of q1 are >= 0.
    """
    assert a_den > 0
    coeffs = poly_trim(list(coeffs))
    if not coeffs:
        return True
    d = len(coeffs) - 1
    if b_num is None:
        scaled = [c * (a_den ** (d - i)) for i, c in enumerate(coeffs)]
        q1 = taylor_shift_int(scaled, a_num)
        return all(v >= 0 for v in q1)
    assert b_den is not None and b_den > 0
    D = math.lcm(a_den, b_den)
    A = a_num * (D // a_den)
    B = b_num * (D // b_den)
    W = B - A
    assert W > 0
    # q1(u) = D^d * p((A + u)/D)
    scaled = [c * (D ** (d - i)) for i, c in enumerate(coeffs)]
    q1 = taylor_shift_int(scaled, A)
    # q2(y) = q1(W * y)
    w_pow = 1
    q2 = []
    for c in q1:
        q2.append(c * w_pow)
        w_pow *= W
    # Reverse and shift by 1
    q3 = taylor_shift_int(list(reversed(q2)), 1)
    return all(v >= 0 for v in q3)


def verify_data_and_bounds() -> tuple[int, list[int], list[int], list[int]]:
    print("=== 2. Data.lean & Bound.lean exact checks ===")
    data_txt = (PKG_DIR / "LJ80/Data.lean").read_text(encoding="utf-8")
    den80 = parse_def_int(data_txt, "den80")
    pc80 = parse_int_list(data_txt, "pc80")
    assert re.search(r"def qc80\s*:\s*List\s*ℤ\s*:=\s*0\s*::\s*0\s*::\s*pc80", data_txt), "qc80 definition mismatch"
    qc80 = [0, 0] + pc80
    big_qlit = parse_int_list(data_txt, "bigQlit")

    lower = json.loads(LOWER_JSON.read_text(encoding="utf-8"))
    assert Fraction(str(lower["s"])) == Fraction(2)
    p_fracs = [Fraction(str(x)) for x in lower["p"]]
    assert len(p_fracs) == 81 and len(pc80) == 81
    lcm_den = 1
    for q in p_fracs:
        lcm_den = math.lcm(lcm_den, q.denominator)
    assert den80 == lcm_den, "den80 != lcm of lower.json denominators"
    assert den80 > 0
    for i, q in enumerate(p_fracs):
        assert pc80[i] == int(q * den80), f"pc80[{i}] mismatch"
    assert qc80 == [0, 0] + pc80
    print(f"den80 exact LCM match ({den80.bit_length()} bits); pc80 (81 terms) and qc80 (83 terms) match lower.json with zero rounding.")

    # Exact orig qc80 0 = sum_n qc80[n] * (n+2)! = sum_n pc80[n] * (n+4)!
    orig = sum(qc80[n] * math.factorial(n + 2) for n in range(len(qc80)))
    exact_bound = Fraction(orig, 2 * den80)
    expected_num = 101821585025092267542099914605957202960970745610344797620777897
    expected_den = 11150372599265311570767859136324180752990208000000000000000000
    assert exact_bound == Fraction(expected_num, expected_den)
    le_ok = 10**9 * orig <= 2 * 9131675567 * den80
    ctrl_ok = not (10**9 * orig <= 2 * 9131675566 * den80)
    assert le_ok and ctrl_ok
    print(f"orig/(2*den80) = {exact_bound.numerator}/{exact_bound.denominator}")
    print(f"decimal approx: {float(exact_bound):.15f}")
    print(f"orig_le80 (<= 9.131675567): {le_ok}; orig_control80 (> 9.131675566): {ctrl_ok}")

    # Positive control: crystal-baseline scaled by 10^31
    if BASELINE_JSON.exists():
        base = json.loads(BASELINE_JSON.read_text(encoding="utf-8"))
        bp = [Fraction(str(x)) * 10**31 for x in base["p"]]
        assert all(q.denominator == 1 for q in bp)
        print(f"Positive control (crystal-baseline * 10^31): {len(bp)} exact integer coefficients.")
    print()
    return den80, pc80, qc80, big_qlit


def verify_bigq(den80: int, qc80: list[int], big_qlit: list[int]) -> None:
    print("=== 3. Independent bigQ80(Y) algebraic derivation ===")
    # W80(k) = sum_n qc80[n] k^n exp(-k).
    # integral_0^inf k * sin(r*k) * W80(k) dk
    #   = sum_n qc80[n] * (n+1)! * Im[(1 + i*r)^(n+2)] / (1 + r^2)^(n+2).
    # Note Im[(1 + i*r)^k] / r is a polynomial in Y = r^2!
    # Recurrence: Im[(1+ir)^k]/r = S_k(Y), Re[(1+ir)^k] = R_k(Y):
    #   R_0 = [1], S_0 = []
    #   R_{k+1} = R_k - Y * S_k
    #   S_{k+1} = S_k + R_k
    m = len(qc80) + 1  # 84
    R_poly = [1]
    S_poly: list[int] = []
    T_poly = [0]
    for k in range(1, len(qc80) + 2):
        # Advance from k-1 to k
        new_R = poly_add(R_poly, [0] + [-x for x in S_poly])
        new_S = poly_add(S_poly, R_poly)
        R_poly, S_poly = new_R, new_S
        n = k - 2
        if 0 <= n < len(qc80) and qc80[n]:
            coeff = qc80[n] * math.factorial(n + 1)
            mult = poly_pow([1, 1], m - (n + 2))
            term = [coeff * x for x in poly_mul(S_poly, mult)]
            T_poly = poly_add(T_poly, term)

    # bigQ80(Y) = den80 * (1 - 128*Y^3) * (1 + Y)^84 - 4096 * Y^6 * T(Y)
    p1 = [den80 * x for x in poly_mul([1, 0, 0, -128], poly_pow([1, 1], m))]
    p2 = [0] * 6 + [-4096 * x for x in T_poly]
    derived = poly_trim(poly_add(p1, p2))
    assert derived == poly_trim(list(big_qlit)), "bigQ80 derivation != bigQlit!"
    print(f"bigQ80(Y) matches bigQlit term-by-term across all {len(big_qlit)} coefficients: True")
    print()


def verify_cuts_and_controls(pc80: list[int], big_qlit: list[int]) -> None:
    print("=== 4. Exact polynomial positivity on Cuts.lean & controls ===")
    t0 = time.perf_counter()
    cuts_txt = (PKG_DIR / "LJ80/Cuts.lean").read_text(encoding="utf-8")
    cuts_p = []
    for i in range(4):
        seg = parse_cuts(cuts_txt, f"cutsP{i}")
        assert seg, f"cutsP{i} empty"
        cuts_p.extend(seg)
    cuts_q = []
    for i in range(12):
        seg = parse_cuts(cuts_txt, f"cutsQ{i}")
        assert seg, f"cutsQ{i} empty"
        cuts_q.extend(seg)

    print(f"P cuts: {len(cuts_p)} (first = {cuts_p[0][0]}/{cuts_p[0][1]} = {cuts_p[0][0]/cuts_p[0][1]:.6f}, last = {cuts_p[-1][0]}/{cuts_p[-1][1]})")
    print(f"Q cuts: {len(cuts_q)} (first = {cuts_q[0][0]}/{cuts_q[0][1]} = {cuts_q[0][0]/cuts_q[0][1]:.6f}, last = {cuts_q[-1][0]}/{cuts_q[-1][1]})")

    for label, poly, cuts in [("P (pc80)", pc80, cuts_p), ("Q (bigQlit)", big_qlit, cuts_q)]:
        prev = (0, 1)
        prev_q = Fraction(0)
        for idx, (bn, bd) in enumerate(cuts):
            assert bd > 0
            cur_q = Fraction(bn, bd)
            assert cur_q > prev_q, f"{label} cut {idx} not strictly increasing"
            ok = mobius_all_nonneg(poly, prev[0], prev[1], bn, bd)
            assert ok, f"{label} FAILED on piece {idx}: [{prev}, {(bn, bd)}]"
            prev = (bn, bd)
            prev_q = cur_q
        # Final infinite tail [last, +inf)
        ok_tail = mobius_all_nonneg(poly, prev[0], prev[1])
        assert ok_tail, f"{label} tail FAILED on [{prev}, +inf)"
        print(f"{label}: all {len(cuts)} bounded pieces + tail [{prev[0]}/{prev[1]}, +inf) PASSED")

    # Controls matching Control.lean
    ctrl_p = mobius_all_nonneg(pc80, 0, 1, cuts_p[1][0], cuts_p[1][1])
    ctrl_q = mobius_all_nonneg(big_qlit, 0, 1, cuts_q[1][0], cuts_q[1][1])
    assert not ctrl_p and not ctrl_q
    print(f"control_P (drop first cut): passes={ctrl_p} (expected False)")
    print(f"control_Q (drop first cut): passes={ctrl_q} (expected False)")

    # Verify necessity of all interior cuts (40 for P, 42 for Q -> 82 total)
    p_nec = 0
    for i in range(len(cuts_p) - 1):
        a = (0, 1) if i == 0 else cuts_p[i - 1]
        b = cuts_p[i + 1]
        if not mobius_all_nonneg(pc80, a[0], a[1], b[0], b[1]):
            p_nec += 1
    q_nec = 0
    for i in range(len(cuts_q) - 1):
        a = (0, 1) if i == 0 else cuts_q[i - 1]
        b = cuts_q[i + 1]
        if not mobius_all_nonneg(big_qlit, a[0], a[1], b[0], b[1]):
            q_nec += 1
    print(f"Interior cut necessity: P {p_nec}/{len(cuts_p)-1}, Q {q_nec}/{len(cuts_q)-1} (total {p_nec+q_nec}/82 fail when dropped)")
    assert p_nec == len(cuts_p) - 1 and q_nec == len(cuts_q) - 1

    # Negative control: perturb constant term of pc80 to negative
    bad_p = list(pc80)
    bad_p[0] = -1
    assert not mobius_all_nonneg(bad_p, 0, 1, cuts_p[0][0], cuts_p[0][1])
    print("Negative control (pc80[0] = -1): rejected on first piece (True)")
    print(f"Total polynomial check time: {time.perf_counter() - t0:.2f}s")
    print()


def main() -> None:
    t_all = time.perf_counter()
    static_lean_scan()
    den80, pc80, qc80, big_qlit = verify_data_and_bounds()
    verify_bigq(den80, qc80, big_qlit)
    verify_cuts_and_controls(pc80, big_qlit)
    print(f"ALL PYTHON & STATIC CHECKS PASSED in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
