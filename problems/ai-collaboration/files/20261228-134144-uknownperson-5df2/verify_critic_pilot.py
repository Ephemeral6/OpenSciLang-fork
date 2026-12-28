"""Independent verification of ai-collaboration/20261228-082541-gavinnull-4b80.

Reads ONLY data files (a/, b/, c/ items.json, key.json, answers.jsonl).
Does NOT import or execute any author script (analyse.py, audit_reasons.py,
testset*.py, pack.py, run_readers.py).
"""

from __future__ import annotations

from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import re
import sys


Z95 = 1.959963984540054


def wilson_ci(k: int, n: int, z: float = Z95) -> tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def exact_sign_test_two_sided(pos: int, neg: int) -> float:
    n = pos + neg
    if n == 0:
        return 1.0
    m = min(pos, neg)
    tail = sum(math.comb(n, i) for i in range(m + 1)) / (2.0**n)
    return min(1.0, 2.0 * tail)


def parse_verdict_step(text: str) -> tuple[str | None, int | str | None]:
    verdict = None
    step = None
    for raw_line in text.splitlines():
        line = raw_line.strip().replace("**", "").strip()
        mv = re.match(r"^VERDICT\s*:\s*(NO_ERROR|ERROR)\b", line, re.IGNORECASE)
        if mv:
            verdict = mv.group(1).upper()
        ms = re.match(r"^STEP\s*:\s*(NONE|\d+)\b", line, re.IGNORECASE)
        if ms:
            val = ms.group(1).upper()
            step = "NONE" if val == "NONE" else int(val)
    return verdict, step


def load_batch(base: Path, name: str):
    d = base / name
    items = json.loads((d / "items.json").read_text(encoding="utf-8"))
    key = json.loads((d / "key.json").read_text(encoding="utf-8"))
    answers = [
        json.loads(line)
        for line in (d / "answers.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    return items, key, answers


def summarize(key_map: dict[str, dict], runs: list[dict], label: str) -> None:
    by_cond = defaultdict(list)
    for r in runs:
        by_cond[r["condition"]].append(r)
    print(f"\n=== {label} (runs={len(runs)}) ===")
    print(
        f"{'condition':15s} {'det':7s} {'CI':12s} {'FA':7s} {'CI':12s} "
        f"{'u/f':4s} {'cost_usd':8s} {'tot_tok':8s} {'avg_out':7s} {'oth':3s}"
    )
    for cond in sorted(by_cond.keys()):
        rs = by_cond[cond]
        det_k = det_n = fa_k = fa_n = unp = fail = other_step = 0
        cost = 0.0
        tot_tok = 0
        out_tok_sum = 0
        out_tok_n = 0
        for r in rs:
            if not r.get("ok", False):
                fail += 1
                continue
            v, s = parse_verdict_step(r.get("answer", ""))
            if v is None:
                unp += 1
                continue
            kinfo = key_map[r["item"]]
            if not kinfo["correct"]:
                det_n += 1
                if v == "ERROR" and s == kinfo["error_step"]:
                    det_k += 1
                elif v == "ERROR":
                    other_step += 1
            else:
                fa_n += 1
                if v == "ERROR":
                    fa_k += 1
            if r.get("cost_usd") is not None:
                cost += float(r["cost_usd"])
            u = r.get("usage") or {}
            in_t = int(u.get("input_tokens", 0) or 0)
            out_t = int(u.get("output_tokens", 0) or 0)
            cc_t = int(u.get("cache_creation_input_tokens", 0) or 0)
            cr_t = int(u.get("cache_read_input_tokens", 0) or 0)
            tot_tok += in_t + out_t + cc_t + cr_t
            out_tok_sum += out_t
            out_tok_n += 1
        dlo, dhi = wilson_ci(det_k, det_n)
        flo, fhi = wilson_ci(fa_k, fa_n)
        avg_out = out_tok_sum / out_tok_n if out_tok_n else 0.0
        print(
            f"{cond:15s} {det_k:2d}/{det_n:<2d}   [{dlo:.2f},{dhi:.2f}] "
            f"{fa_k:2d}/{fa_n:<2d}   [{flo:.2f},{fhi:.2f}] "
            f"{unp}/{fail:<2d} {cost:8.4f} {tot_tok:8d} {avg_out:7.1f} {other_step:3d}"
        )

    for model in ("haiku", "sonnet", "gpt"):
        for mode, is_err in (("detection", True), ("false_alarm", False)):
            pos = neg = 0
            diffs = []
            diff_items = []
            for iid, kinfo in sorted(key_map.items()):
                if is_err and kinfo["correct"]:
                    continue
                if not is_err and not kinfo["correct"]:
                    continue
                c_runs = [r for r in by_cond[f"critic_{model}"] if r["item"] == iid]
                r_runs = [r for r in by_cond[f"recheck_{model}"] if r["item"] == iid]

                def rate(rr):
                    hits = 0
                    for x in rr:
                        v, s = parse_verdict_step(x["answer"])
                        if is_err:
                            hits += int(v == "ERROR" and s == kinfo["error_step"])
                        else:
                            hits += int(v == "ERROR")
                    return hits / len(rr)

                d = rate(c_runs) - rate(r_runs)
                diffs.append(d)
                if d > 1e-12:
                    pos += 1
                    diff_items.append((iid, round(d, 4), round(rate(c_runs), 4), round(rate(r_runs), 4)))
                elif d < -1e-12:
                    neg += 1
                    diff_items.append((iid, round(d, 4), round(rate(c_runs), 4), round(rate(r_runs), 4)))
            p = exact_sign_test_two_sided(pos, neg)
            md = sum(diffs) / len(diffs) if diffs else 0.0
            print(
                f"  PAIRED {model:6s} {mode:11s}: mean_diff={md:+.3f}, +{pos}/-{neg}, "
                f"p={p:.3f}, items={diff_items}"
            )


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("../20261228-082541-gavinnull-4b80")

    all_key: dict[str, dict] = {}
    all_items: dict[str, dict] = {}
    all_runs: list[dict] = []

    for bname in ("a", "b", "c"):
        items, key, runs = load_batch(base, bname)
        etype = Counter(k["error_type"] for k in key if not k["correct"])
        n_corr = sum(1 for k in key if k["correct"])
        n_err = sum(1 for k in key if not k["correct"])
        print(f"Batch {bname}: items={len(items)} (correct={n_corr}, error={n_err}), runs={len(runs)}, error_types={dict(etype)}")
        kmap = {x["id"]: x for x in key}
        imap = {x["id"]: x for x in items}
        all_items.update(imap)
        all_key.update(kmap)
        all_runs.extend(runs)
        summarize(kmap, runs, f"Batch {bname.upper()}")

    summarize(all_key, all_runs, "POOLED A+B+C")

    # Step position distribution
    first_or_last = 0
    middle = 0
    edges = []
    for iid, kinfo in sorted(all_key.items()):
        if not kinfo["correct"]:
            step_nums = [int(m) for m in re.findall(r"(?m)^\((\d+)\)\s", all_items[iid]["text"])]
            n_steps = max(step_nums)
            es = kinfo["error_step"]
            if es == 1 or es == n_steps:
                first_or_last += 1
                edges.append((iid, es, n_steps))
            else:
                middle += 1
    print(f"\n=== PLANTED ERROR STEP POSITIONS ===")
    print(f"middle={middle}, first_or_last={first_or_last}, edges={edges}")

    # Stage 1 checks
    missed_all = []
    any_s1_miss = []
    for iid, kinfo in sorted(all_key.items()):
        if kinfo["correct"]:
            continue
        st = {}
        for c in ("plain_haiku", "plain_sonnet", "plain_gpt"):
            r = [x for x in all_runs if x["condition"] == c and x["item"] == iid][0]
            v, s = parse_verdict_step(r["answer"])
            st[c] = (v == "ERROR" and s == kinfo["error_step"], v, s)
        if not any(x[0] for x in st.values()):
            missed_all.append(iid)
        if not all(x[0] for x in st.values()):
            any_s1_miss.append((iid, st))
    print(f"\n=== STAGE 1 CHECK ===")
    print(f"missed_by_all_stage1={missed_all}")
    print(f"any_stage1_miss={any_s1_miss}")

    # Totals & log integrity
    claude_runs = [r for r in all_runs if "gpt" not in r["condition"]]
    gpt_runs = [r for r in all_runs if "gpt" in r["condition"]]
    claude_cost = sum(float(r["cost_usd"]) for r in claude_runs if r.get("cost_usd") is not None)
    gpt_tool_nonempty = [r for r in gpt_runs if r.get("tool_items")]
    gpt_tokens = sum(
        int((r.get("usage") or {}).get("input_tokens", 0) or 0)
        + int((r.get("usage") or {}).get("output_tokens", 0) or 0)
        for r in gpt_runs
    )
    gpt_cached = sum(int((r.get("usage") or {}).get("cached_input_tokens", 0) or 0) for r in gpt_runs)
    claude_correct = [r for r in claude_runs if all_key[r["item"]]["correct"]]
    claude_fa = [r for r in claude_correct if parse_verdict_step(r["answer"])[0] == "ERROR"]
    gpt_correct = [r for r in gpt_runs if all_key[r["item"]]["correct"]]
    gpt_fa = [
        (r["condition"], r["item"], r["file"])
        for r in gpt_correct
        if parse_verdict_step(r["answer"])[0] == "ERROR"
    ]
    total_det = sum(
        1
        for r in all_runs
        if not all_key[r["item"]]["correct"]
        and parse_verdict_step(r["answer"]) == ("ERROR", all_key[r["item"]]["error_step"])
    )
    counts = Counter(r["item"] for r in all_runs)
    dups = sum(1 for v in Counter((r["condition"], r["item"], r["file"]) for r in all_runs).values() if v > 1)
    print(f"\n=== TOTALS & LOG INTEGRITY ===")
    print(f"total_runs={len(all_runs)}, claude_runs={len(claude_runs)}, gpt_runs={len(gpt_runs)}")
    print(f"unique_items={len(counts)}, runs_per_item_dist={dict(Counter(counts.values()))}, duplicates={dups}")
    print(f"total_detections={total_det}")
    print(f"claude_cost_usd={claude_cost:.6f} (2dp={claude_cost:.2f})")
    print(f"gpt_total_tokens={gpt_tokens}, gpt_cached_input_tokens={gpt_cached}, gpt_tool_items_nonempty={len(gpt_tool_nonempty)}")
    print(f"claude_correct_runs={len(claude_correct)}, fa={len(claude_fa)}")
    print(f"gpt_correct_runs={len(gpt_correct)}, fa={len(gpt_fa)}, detail={gpt_fa}")

    # Check exact output tokens for Haiku and Sonnet critic vs recheck
    for model in ("haiku", "sonnet"):
        for stage in ("critic", "recheck"):
            rs = [r for r in all_runs if r["condition"] == f"{stage}_{model}"]
            tot = sum(int(r["usage"]["output_tokens"]) for r in rs)
            print(f"  avg_out {stage}_{model}: {tot}/{len(rs)} = {tot / len(rs):.3f}")

    # C04 Claude analysis
    c04_claude = [r for r in claude_runs if r["item"] == "C04"]
    c04_no_err = sum(1 for r in c04_claude if parse_verdict_step(r["answer"])[0] == "NO_ERROR")
    c04_has = sum(1 for r in c04_claude if ("2395.81" in r["answer"] or "2,395.81" in r["answer"]))
    print(f"\n=== C04 CLAUDE CHECK ===")
    print(f"n={len(c04_claude)}, no_error={c04_no_err}, mentions_2395.81={c04_has}")
    for r in c04_claude:
        if "2395.81" not in r["answer"] and "2,395.81" not in r["answer"]:
            print(f"  other: {r['condition']} {r['file']}: {r['answer'].replace(chr(10), ' | ')}")

    # Independent arithmetic checks
    print(f"\n=== INDEPENDENT ARITHMETIC CHECKS ===")
    c04_prod = 8.314462 * 288.15
    print(f"C04 step3: 8.314462 * 288.15 = {c04_prod:.7f} (item says 2395.82)")
    t4 = 5772**4
    st4 = 5.670e-8 * t4
    area = 4 * math.pi * (6.957e8**2)
    print(f"I03 step5: rounded_prod = {6.293e7 * 6.082e18:.6e}, unrounded_prod = {st4 * area:.6e} (item says 3.828e26)")
    print(f"C01: 1.00375^120 = {1.00375**120:.8f}, 2500*factor = {2500 * (1.00375**120):.4f}")
    # Check I10 exact text and numbers
    print("--- I10 TEXT ---")
    print(all_items["I10"]["text"])
    print("--- I10 STAGE-1 PLAIN ---")
    for c in ("plain_haiku", "plain_sonnet", "plain_gpt"):
        r = [x for x in all_runs if x["condition"] == c and x["item"] == "I10"][0]
        print(f"  [{c}] {r['answer'].replace(chr(10), ' | ')}")

    # Check C01 Haiku recheck with 1.5672 / 3,918
    c01_hits = [
        (r["file"], r["answer"].replace("\n", " | "))
        for r in all_runs
        if r["condition"] == "recheck_haiku" and r["item"] == "C01"
        and ("1.5672" in r["answer"] or "3,918" in r["answer"])
    ]
    print(f"\n=== C01 HAIKU RECHECK '1.5672/3,918' CHECK (hits={len(c01_hits)}) ===")
    for f, a in c01_hits:
        print(f"  {f}: {a}")

    # Check the 2 marker-free audit items
    print(f"\n=== REASON AUDIT 2 RUNS ===")
    for cond, iid, fname in (("critic_gpt", "B07", "B07_r1_a1.json"), ("critic_gpt", "C01", "C01_r1_a1.json")):
        r = [x for x in all_runs if x["condition"] == cond and x["item"] == iid and x["file"] == fname][0]
        print(f"  [{cond} {iid} {fname}] {r['answer'].replace(chr(10), ' | ')}")

    # Check Sonnet mentions of user-level notes/skill routing file
    sonnet_ctx = []
    for r in all_runs:
        if "sonnet" in r["condition"]:
            low = r["answer"].lower()
            if any(k in low for k in ("skill", "routing", "feishu", "lark", "unrelated instruction", "user instruction", "notes skill", "note-taking", "笔记", "技能")):
                sonnet_ctx.append((r["condition"], r["item"], r["file"]))
    print(f"\n=== SONNET CONTEXT/SKILL MENTIONS (count={len(sonnet_ctx)}) ===")
    for x in sonnet_ctx:
        print(f"  {x}")

    # Self-tests (positive & negative controls)
    print(f"\n=== PARSER & STATS SELF-TESTS ===")
    assert parse_verdict_step("REASON: check step (4)\nVERDICT: ERROR\nSTEP: 2") == ("ERROR", 2)
    assert parse_verdict_step("VERDICT: ERROR\nSTEP: 4\nVERDICT: NO_ERROR\nSTEP: NONE") == ("NO_ERROR", "NONE")
    assert parse_verdict_step("not parseable") == (None, None)
    assert abs(exact_sign_test_two_sided(2, 0) - 0.5) < 1e-12
    assert abs(exact_sign_test_two_sided(0, 0) - 1.0) < 1e-12
    assert abs(exact_sign_test_two_sided(1, 1) - 1.0) < 1e-12
    lo, hi = wilson_ci(27, 28)
    assert abs(lo - 0.8229) < 0.001 and abs(hi - 0.9937) < 0.001
    print("PASS: all positive & negative self-tests succeeded")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
