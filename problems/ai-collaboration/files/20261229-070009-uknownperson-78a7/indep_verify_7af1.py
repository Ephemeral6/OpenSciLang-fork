#!/usr/bin/env python3
"""Independent verification of ai-collaboration/20261226-143646-gavinnull-7af1.

Usage: python indep_verify_7af1.py <macro-review-16-dir> <claude_answers.json>
Pure Python stdlib (fractions.Fraction, itertools, math, json, hashlib, random).
Does NOT execute analyze.py or recompute.py from the original records.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import pathlib
import random
import sys
from fractions import Fraction as F


def parse_and_grade_table(prompt: str) -> tuple[list[str], list[float]]:
    key: list[str] = []
    diffs: list[float] = []
    for line in prompt.splitlines():
        s = line.strip()
        if not s or not s[0].isdigit():
            continue
        idx_tok, rest = s.split(None, 1)
        left, right = [part.strip().split() for part in rest.split("|")]
        assert len(left) == 3 and len(right) == 3, idx_tok
        avg_a = sum(F(t) for t in left) / 3
        avg_b = sum(F(t) for t in right) / 3
        key.append("Y" if avg_a > avg_b else "N")
        diffs.append(float(abs(avg_a - avg_b)))
    assert len(key) == 24
    return key, diffs


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return num / (dx * dy) if dx > 0 and dy > 0 else 0.0


def maj_correct(err_rows: list[list[int]], idxs: tuple[int, ...]) -> int:
    k = len(idxs)
    need = k // 2 + 1
    return sum(1 for q in range(24) if sum(err_rows[i][q] for i in idxs) < need)


def main() -> None:
    m_dir = pathlib.Path(sys.argv[1])
    c_path = pathlib.Path(sys.argv[2])

    proto = json.loads((m_dir / "protocol.json").read_text(encoding="utf-8"))
    resp = json.loads((m_dir / "responses.json").read_text(encoding="utf-8"))
    cl = json.loads(c_path.read_text(encoding="utf-8"))

    # 1. Prompt SHA-256 and exact prompt diff vs firstB
    p_sha = hashlib.sha256(cl["prompt"].encode("utf-8")).hexdigest()
    print(f"=== 1. PROMPT HASH & EXACT ANSWER KEY ===")
    print(f"  prompt_sha256 match: {p_sha == cl['prompt_sha256']} ({p_sha})")
    key, diffs = parse_and_grade_table(cl["prompt"])
    keyB = list(proto["keyB"].replace(" ", "")) if isinstance(proto["keyB"], str) else list(proto["keyB"])
    print(f"  recomputed key == protocol keyB: {key == keyB}")
    assert key == keyB
    # Negative/positive/equal controls on Fraction comparator
    assert F(1, 2) > F(1, 3) and not (F(1, 3) > F(1, 2)) and not (F(1, 2) > F(2, 4))
    print("  comparator controls (+, -, =): PASS")

    # 2. Extract GPT round-2 & Sonnet completed answers
    gpt_err: list[list[int]] = []
    for rec in resp:
        r2 = next(a["completed"] for a in rec["attempts"] if a["round"] == 2)
        ans = r2.strip().split()
        assert len(ans) == 24
        gpt_err.append([int(a != k) for a, k in zip(ans, key)])
    assert len(gpt_err) == 16

    son_readers = [r for r in cl["readers"] if r["status"] == "completed"]
    son_err: list[list[int]] = []
    son_names: list[str] = []
    for r in son_readers:
        ans = r["answer"].strip().split()
        assert len(ans) == 24
        son_names.append(r["reader"])
        son_err.append([int(a != k) for a, k in zip(ans, key)])
    assert len(son_err) == 9

    g_tot = [sum(row) for row in gpt_err]
    s_tot = [sum(row) for row in son_err]
    g_q = [sum(gpt_err[i][q] for i in range(16)) for q in range(24)]
    s_q = [sum(son_err[i][q] for i in range(9)) for q in range(24)]
    print(f"\n=== 2. INDIVIDUAL ERRORS ===")
    print(f"  GPT: {sum(g_tot)}/384, range=[{min(g_tot)}, {max(g_tot)}], mean correct={24 - sum(g_tot)/16:.2f}")
    print(f"  Sonnet: {sum(s_tot)}/216, range=[{min(s_tot)}, {max(s_tot)}], mean correct={24 - sum(s_tot)/9:.2f}")
    print("  Sonnet error details:")
    for name, row in zip(son_names, son_err):
        errs = [q + 1 for q, e in enumerate(row) if e]
        if errs:
            print(f"    {name}: Q{errs} (key={[key[q-1] for q in errs]})")
    for q in (4, 14, 16, 19, 24):
        print(f"    Q{q:02d}: |diff|={diffs[q-1]:.2e}, GPT={g_q[q-1]}/16, Sonnet={s_q[q-1]}/9")
    rest_g = sum(g_q[q - 1] for q in range(1, 25) if q not in (4, 14, 16, 19, 24))
    rest_s = sum(s_q[q - 1] for q in range(1, 25) if q not in (4, 14, 16, 19, 24))
    print(f"    other 19: GPT={rest_g}/304, Sonnet={rest_s}/171")

    # 3. Co-errors
    def co_err(A, B, same=False):
        pairs = 0
        shared = 0
        exp_u = 0.0
        for i in range(len(A)):
            j0 = i + 1 if same else 0
            for j in range(j0, len(B)):
                pairs += 1
                shared += sum(A[i][q] & B[j][q] for q in range(24))
                exp_u += sum(A[i]) * sum(B[j]) / 24.0
        return pairs, shared, pairs * 24, exp_u, (shared / exp_u if exp_u > 0 else 0.0)

    print("\n=== 3. PAIRWISE CO-ERRORS ===")
    for lbl, res in [
        ("GPT-GPT", co_err(gpt_err, gpt_err, True)),
        ("GPT-Sonnet", co_err(gpt_err, son_err, False)),
        ("Sonnet-Sonnet", co_err(son_err, son_err, True)),
    ]:
        print(f"  {lbl:14s}: pairs={res[0]:3d}, shared={res[1]}/{res[2]}, exp_unif={res[3]:.2f}, ratio={res[4]:.2f}")
    exp_prop = sum(g_q[q] * (4.0 * g_q[q] / sum(g_q)) for q in range(24))
    print(f"  GPT-Sonnet exp under GPT-prop placement: {exp_prop:.2f}")
    s_err_qs = [q for q in range(24) if s_q[q] > 0]
    p_gpt_model = 1.0
    for q in s_err_qs:
        p_gpt_model *= g_q[q] / sum(g_q)
    p_unif_model = (1.0 / 24.0) ** len(s_err_qs)
    print(f"  Likelihood ratio (GPT-prop / uniform) on 4 Sonnet errors: {p_gpt_model / p_unif_model:.2f}")

    # 4. Pearson r + permutation test + Q4 probabilities
    r_obs = pearson([float(x) for x in g_q], [float(x) for x in s_q])
    rng = random.Random(20261226)
    n_perm = 50000
    g_flt = [float(x) for x in g_q]
    s_flt = [float(x) for x in s_q]
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(s_flt)
        if abs(pearson(g_flt, s_flt)) >= abs(r_obs) - 1e-15:
            ge += 1
    print(f"\n=== 4. CORRELATION, Q4 & MAJORITY VOTE ===")
    print(f"  Pearson r={r_obs:.3f}, two-sided perm p ({n_perm} perms)={ge/n_perm:.3f}")
    p_q4_same = (6.0 / 16.0) ** 9
    p_q4_unif = (23.0 / 24.0) ** 4
    p_q4_prop = ((sum(g_q) - g_q[3]) / sum(g_q)) ** 4
    print(f"  Q4 (0/9 err): same-rate={p_q4_same:.2e}, unif={p_q4_unif:.3f}, GPT-prop={p_q4_prop:.3f}")

    # Majority votes k=3 and k=5
    all_err = gpt_err + son_err
    for k in (3, 5):
        print(f"  k={k} majority vote avg correct:")
        for ng in range(k, -1, -1):
            ns = k - ng
            tot = 0
            cnt = 0
            for gs in itertools.combinations(range(16), ng):
                for ss in itertools.combinations(range(16, 25), ns):
                    tot += maj_correct(all_err, gs + ss)
                    cnt += 1
            print(f"    {ng}G+{ns}S ({cnt:6d} combos): {tot / cnt:.2f}")

    # k=3 single-reader swap worsening count
    worse = 0
    total_swaps = 0
    for g3 in itertools.combinations(range(16), 3):
        base = maj_correct(all_err, g3)
        for rep in range(3):
            kept = tuple(x for i, x in enumerate(g3) if i != rep)
            for s in range(16, 25):
                total_swaps += 1
                if maj_correct(all_err, kept + (s,)) < base:
                    worse += 1
    print(f"  k=3 single G->S swaps worse: {worse}/{total_swaps}")

    # Post-hoc equal-accuracy (14 GPT >1 err pairs + 1-err GPT vs 1-err Sonnet)
    g_gt1 = [i for i in range(16) if g_tot[i] > 1]
    g_eq1 = [i for i in range(16) if g_tot[i] == 1]
    s_eq1 = [16 + i for i in range(9) if s_tot[i] == 1]
    assert len(g_gt1) == 14 and len(g_eq1) == 2 and len(s_eq1) == 4
    pairs91 = list(itertools.combinations(g_gt1, 2))
    avg_g = sum(maj_correct(all_err, p + (g,)) for p in pairs91 for g in g_eq1) / (len(pairs91) * len(g_eq1))
    avg_s = sum(maj_correct(all_err, p + (s,)) for p in pairs91 for s in s_eq1) / (len(pairs91) * len(s_eq1))
    print(f"  Equal-accuracy 1-err 3rd reader: GPT={avg_g:.3f}, Sonnet={avg_s:.3f}, diff={avg_s-avg_g:+.3f}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
