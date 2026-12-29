"""Independent verification script for ai-collaboration/20261226-150802-ephemeral6-0f28.
Reads macro-review-16 (protocol.json, responses.json) and 20261226-143646-gavinnull-7af1
(claude_answers.json) directly without running or importing author scripts.
Usage (from repo root, single-threaded):
  python verify_0f28.py
"""
from collections import Counter
import difflib
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import sys

PROTO = Path("problems/ai-collaboration/files/macro-review-16/protocol.json")
RESP = Path("problems/ai-collaboration/files/macro-review-16/responses.json")
CLAUDE = Path("problems/ai-collaboration/files/20261226-143646-gavinnull-7af1/claude_answers.json")


def parse_yn(text):
    toks = text.split()
    assert len(toks) == 24 and all(t in ("Y", "N") for t in toks), f"Unexpected answer: {text!r}"
    return toks


def exact_key_from_prompt(prompt_text):
    lines = [ln.strip() for ln in prompt_text.splitlines() if ln.strip()]
    out = []
    for ln in lines:
        if "|" in ln and ln[:2].isdigit():
            left, right = ln.split("|")
            a_toks = left.split()[1:]
            b_toks = right.split()
            assert len(a_toks) == 3 and len(b_toks) == 3
            sum_a = sum(Fraction(t) for t in a_toks)
            sum_b = sum(Fraction(t) for t in b_toks)
            out.append("Y" if sum_a > sum_b else "N")
    assert len(out) == 24
    return "".join(out)


def pearson_r(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    num = sum((a - mx) * (b - my) for a, b in zip(x, y))
    dx = sum((a - mx) ** 2 for a in x)
    dy = sum((b - my) ** 2 for b in y)
    return num / math.sqrt(dx * dy) if dx > 0 and dy > 0 else 0.0


def main():
    proto = json.loads(PROTO.read_text(encoding="utf-8"))
    resp = json.loads(RESP.read_text(encoding="utf-8"))
    claude = json.loads(CLAUDE.read_text(encoding="utf-8"))

    # 1. Prompt SHA-256 and diff vs firstB
    prompt = claude["prompt"]
    sha = hashlib.sha256(prompt.encode("utf-8")).hexdigest()
    print(f"sha_match={sha == claude['prompt_sha256']} sha={sha}")
    first_b = proto["firstB"]
    b_lines = first_b.splitlines()
    p_lines = prompt.splitlines()
    diff_rows = [(i, a, b) for i, (a, b) in enumerate(zip(b_lines, p_lines)) if a != b]
    print(f"line_counts: firstB={len(b_lines)} claude={len(p_lines)} differing_lines={[d[0] for d in diff_rows]}")
    for i, a, b in diff_rows:
        print(f"  line {i} diff:")
        for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b).get_opcodes():
            if tag != "equal":
                print(f"    {tag}: {a[i1:i2]!r} -> {b[j1:j2]!r}")

    # 2. Exact key recomputation via Fraction
    key_calc = exact_key_from_prompt(prompt)
    key_proto = proto["keyB"]
    print(f"key_match={key_calc == key_proto} key={key_calc}")

    # 3. Extract readers and errors
    gpt_readers = []
    for rec in resp:
        r2 = [a for a in rec["attempts"] if a["round"] == 2]
        assert len(r2) == 1
        ans = parse_yn(r2[0]["completed"])
        gpt_readers.append((f"G{rec['reader']}", "gpt", ans))

    son_readers = []
    meta = []
    for rec in claude["readers"]:
        meta.append((rec["reader"], rec["status"], rec.get("tool_uses_reported"), rec.get("subagent_tokens")))
        if rec["status"] == "completed":
            ans = parse_yn(rec["answer"])
            son_readers.append((rec["reader"], "sonnet", ans))
    print("claude_meta:", meta)

    key = list(key_calc)
    err_mat = {}
    for name, fam, ans in gpt_readers + son_readers:
        err_mat[name] = [int(a != k) for a, k in zip(ans, key)]

    g_errs = [sum(err_mat[n]) for n, _, _ in gpt_readers]
    s_errs = [(n, [i + 1 for i, e in enumerate(err_mat[n]) if e]) for n, _, _ in son_readers]
    print(f"GPT errors ({len(gpt_readers)}): {g_errs} sum={sum(g_errs)}/{24*len(gpt_readers)}")
    print(f"Sonnet errors ({len(son_readers)}): {s_errs} sum={sum(len(x[1]) for x in s_errs)}/{24*len(son_readers)}")
    print(f"Sonnet error true keys: {[key[i-1] for _, idxs in s_errs for i in idxs]}")

    # Question 4 check
    q4_g = sum(err_mat[n][3] for n, _, _ in gpt_readers)
    q4_s = sum(err_mat[n][3] for n, _, _ in son_readers)
    print(f"Q4 errors: GPT={q4_g}/{len(gpt_readers)} Sonnet={q4_s}/{len(son_readers)}")

    # 4. Per-question Pearson r + 100,000-rep permutation test (fresh seed 2026)
    g_q = [sum(err_mat[n][q] for n, _, _ in gpt_readers) for q in range(24)]
    s_q = [sum(err_mat[n][q] for n, _, _ in son_readers) for q in range(24)]
    r_obs = pearson_r(g_q, s_q)
    rng = random.Random(2026)
    s_perm = list(s_q)
    extreme = 0
    reps = 100_000
    for _ in range(reps):
        rng.shuffle(s_perm)
        if abs(pearson_r(g_q, s_perm)) >= abs(r_obs) - 1e-12:
            extreme += 1
    p_perm = (extreme + 1) / (reps + 1)
    # Positive control: r(g_q, g_q) == 1.0; negative control: reversed/shuffled expectation ~ 0
    print(f"pearson_r={r_obs:.6f} perm_p={p_perm:.4f} (reps={reps}, seed=2026) pos_ctrl={pearson_r(g_q, g_q):.1f}")

    # 5. Pairwise co-errors and expectations
    def pair_stats(list_a, list_b, same_list):
        obs = exp_u = pairs = 0
        if same_list:
            for i in range(len(list_a)):
                ei = err_mat[list_a[i][0]]
                si = sum(ei)
                for j in range(i + 1, len(list_a)):
                    ej = err_mat[list_a[j][0]]
                    sj = sum(ej)
                    pairs += 1
                    obs += sum(a & b for a, b in zip(ei, ej))
                    exp_u += si * sj / 24.0
        else:
            for na, _, _ in list_a:
                ei = err_mat[na]
                si = sum(ei)
                for nb, _, _ in list_b:
                    ej = err_mat[nb]
                    sj = sum(ej)
                    pairs += 1
                    obs += sum(a & b for a, b in zip(ei, ej))
                    exp_u += si * sj / 24.0
        ratio = obs / exp_u if exp_u else 0.0
        return pairs, obs, pairs * 24, exp_u, ratio

    for label, args in (
        ("GPT-GPT", (gpt_readers, gpt_readers, True)),
        ("GPT-Sonnet", (gpt_readers, son_readers, False)),
        ("Sonnet-Sonnet", (son_readers, son_readers, True)),
    ):
        pairs, obs, denom, exp_u, ratio = pair_stats(*args)
        print(f"pair {label:13s}: pairs={pairs:3d} obs={obs}/{denom} exp_unif={exp_u:.4f} ratio={ratio:.4f}")

    # GPT-proportional cross-family expectation: total_S_err * sum(g_q^2) / sum(g_q)
    exp_prop = sum(s_q) * sum(x * x for x in g_q) / sum(g_q)
    print(f"cross_exp_gpt_prop={exp_prop:.4f}")

    # 6. Exhaustive majority votes for k=3 and k=5
    all_readers = gpt_readers + son_readers
    for k in (3, 5):
        sums = Counter()
        cnts = Counter()
        for comb in itertools.combinations(all_readers, k):
            ng = sum(1 for _, fam, _ in comb if fam == "gpt")
            ok = 0
            for q in range(24):
                if sum(err_mat[n][q] for n, _, _ in comb) < k / 2:
                    ok += 1
            sums[ng] += ok
            cnts[ng] += 1
        out = {ng: round(sums[ng] / cnts[ng], 4) for ng in sorted(cnts)}
        print(f"majority k={k}: avg_correct_by_nGPT={out} counts={dict(sorted(cnts.items()))}")

    # 7. Single replacement degradation in k=3 all-GPT triples
    worse = total_swaps = 0
    for comb in itertools.combinations(gpt_readers, 3):
        base = sum(1 for q in range(24) if sum(err_mat[n][q] for n, _, _ in comb) < 1.5)
        for idx in range(3):
            kept = [c for j, c in enumerate(comb) if j != idx]
            for sn in son_readers:
                new_ok = sum(1 for q in range(24) if sum(err_mat[n][q] for n, _, _ in kept + [sn]) < 1.5)
                total_swaps += 1
                if new_ok < base:
                    worse += 1
    print(f"single_swap k=3 worse={worse}/{total_swaps}")

    # Named example: GPT 1, 2, 14 -> replace 14 with S2
    g_by = {n: err_mat[n] for n, _, _ in all_readers}
    def maj_wrong(names):
        return [q + 1 for q in range(24) if sum(g_by[n][q] for n in names) > len(names) / 2]
    print(f"example (G1,G2,G14) wrong={maj_wrong(['G1','G2','G14'])} | (G1,G2,S2) wrong={maj_wrong(['G1','G2','S2'])}")

    # 8. Matched single-reader accuracy comparison (14 GPT with >1 err, 2 GPT with 1 err, 4 Sonnet with 1 err)
    g_gt1 = [n for n, _, _ in gpt_readers if sum(err_mat[n]) > 1]
    g_eq1 = [n for n, _, _ in gpt_readers if sum(err_mat[n]) == 1]
    s_eq1 = [n for n, _, _ in son_readers if sum(err_mat[n]) == 1]
    g_scores = [sum(1 for q in range(24) if (g_by[a][q] + g_by[b][q] + g_by[c][q]) < 2)
                for a, b in itertools.combinations(g_gt1, 2) for c in g_eq1]
    s_scores = [sum(1 for q in range(24) if (g_by[a][q] + g_by[b][q] + g_by[c][q]) < 2)
                for a, b in itertools.combinations(g_gt1, 2) for c in s_eq1]
    print(f"matched_acc: g_gt1={len(g_gt1)} pairs={len(list(itertools.combinations(g_gt1,2)))} "
          f"3rd_GPT(n={len(g_scores)})={sum(g_scores)/len(g_scores):.4f} "
          f"3rd_Sonnet(n={len(s_scores)})={sum(s_scores)/len(s_scores):.4f}")

    # Negative control: synthetic random answers with same error counts should give ratio ~ 1.0
    nrng = random.Random(99)
    synth_obs = []
    for _ in range(200):
        se = {}
        for n, _, _ in all_readers:
            k_err = sum(err_mat[n])
            v = [0] * 24
            for pos in nrng.sample(range(24), k_err):
                v[pos] = 1
            se[n] = v
        obs_c = sum(sum(a & b for a, b in zip(se[na], se[nb])) for na, _, _ in gpt_readers for nb, _, _ in son_readers)
        synth_obs.append(obs_c)
    exp_unif_cross = 14.3333
    print(f"neg_ctrl_uniform_cross_obs_mean={sum(synth_obs)/len(synth_obs):.2f} (expected {exp_unif_cross:.2f})")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
