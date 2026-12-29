#!/usr/bin/env python3
"""Merge and analyze all 144 cells of F1-v2 (flash_lite, flash, pro x 8 worlds x 6 conditions)."""

from __future__ import annotations

import json
import pathlib
import statistics
import sys

SCRATCH = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(SCRATCH))
import frontier_stats as fs

TIERS = ["flash_lite", "flash", "pro"]
CONDS = ["T2_atomic_A", "T2_atomic_B", "T0_free", "T1_cue", "T3_direct_teach", "C_flawed_hint"]


def load_jsonl(path: pathlib.Path):
    if not path.exists():
        return []
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line:
            out.append(json.loads(line))
    return out


def main() -> None:
    manifest = json.loads((SCRATCH / "f1_v2_manifest_8w.json").read_text(encoding="utf-8"))
    wmap = {w["world_id"]: w for w in manifest["worlds"]}

    raw_by_tier = {
        "flash_lite": load_jsonl(SCRATCH / "f1_v2_main_flash_lite.jsonl"),
        "flash": (
            load_jsonl(SCRATCH / "f1_v2_main_flash_fast4.jsonl")
            + load_jsonl(SCRATCH / "f1_v2_main_flash_t0.jsonl")
            + load_jsonl(SCRATCH / "f1_v2_main_flash_cf.jsonl")
        ),
        "pro": (
            load_jsonl(SCRATCH / "f1_v2_main_pro_fast4.jsonl")
            + load_jsonl(SCRATCH / "f1_v2_main_pro_t0.jsonl")
            + load_jsonl(SCRATCH / "f1_v2_main_pro_cf.jsonl")
        ),
    }

    merged = {}
    summary = {}
    for t in TIERS:
        indexed = {(r["world_id"], r["cond"]): r for r in raw_by_tier[t]}
        full_recs = []
        for wid in range(1, 9):
            w = wmap[wid]
            for c in CONDS:
                if (wid, c) in indexed:
                    full_recs.append(indexed[(wid, c)])
                else:
                    gold = w["gold"][c] if c in ("T2_atomic_A", "T2_atomic_B") else w["gold"]["composite"]
                    full_recs.append({
                        "tier": t, "world_id": wid, "cond": c,
                        "ok": False, "error": "budget_540s_exceeded_no_finish", "elapsed_s": 540.0,
                        "correct": 0, "n": len(gold), "acc": 0.0,
                        "recomb_acc": 0.0 if c not in ("T2_atomic_A", "T2_atomic_B") else None,
                        "novel_acc": 0.0 if c not in ("T2_atomic_A", "T2_atomic_B") else None,
                        "preds": [], "gold": gold, "rule_note": "",
                        "tokens": {"input_tokens": 0, "output_tokens": 0, "cache_read_tokens": 0, "total_tokens": 0},
                        "prompt_sha256": w["prompt_sha256"][c],
                    })
        merged[t] = full_recs
        summary[t] = {}
        print(f"\n=== TIER: {t} ===")
        for c in CONDS:
            rs = [r for r in full_recs if r["cond"] == c]
            n_ok = sum(1 for r in rs if r["ok"])
            cor = sum(r["correct"] for r in rs)
            tot = sum(r["n"] for r in rs)
            ci_lo, ci_hi = fs.wilson_ci(cor, tot)
            ok_rs = [r for r in rs if r["ok"]]
            cond_cor = sum(r["correct"] for r in ok_rs)
            cond_tot = sum(r["n"] for r in ok_rs)
            cond_acc = round(cond_cor / cond_tot, 4) if cond_tot else None
            toks_ok = [r["tokens"]["total_tokens"] for r in ok_rs]
            el_ok = [r["elapsed_s"] for r in ok_rs]
            eval_res = fs.robust_multiclass_evalue(
                [r["correct"] for r in rs],
                [r["n"] for r in rs],
                p0=1.0 / 7.0,
                eps=0.05,
                lam=0.5,
            )
            rc_mean = round(statistics.mean(r["recomb_acc"] for r in rs), 4) if c not in ("T2_atomic_A", "T2_atomic_B") else None
            nv_mean = round(statistics.mean(r["novel_acc"] for r in rs), 4) if c not in ("T2_atomic_A", "T2_atomic_B") else None
            rec = {
                "completed": f"{n_ok}/8",
                "n_completed": n_ok,
                "fixed_budget_correct": cor,
                "fixed_budget_total": tot,
                "fixed_budget_acc": round(cor / tot, 4),
                "wilson_95": [ci_lo, ci_hi],
                "conditional_acc": cond_acc,
                "recomb_acc": rc_mean,
                "novel_acc": nv_mean,
                "mean_tok_ok": round(statistics.mean(toks_ok), 1) if toks_ok else None,
                "median_tok_ok": round(statistics.median(toks_ok), 1) if toks_ok else None,
                "mean_elapsed_ok": round(statistics.mean(el_ok), 1) if el_ok else None,
                "robust_evalue_eps005": eval_res,
            }
            summary[t][c] = rec
            print(
                f"  {c:16s} ok={n_ok}/8 | acc={cor:2d}/{tot:2d} ({cor/tot:.3f}) "
                f"95%CI=[{ci_lo:.3f},{ci_hi:.3f}] | cond_acc={cond_acc} | "
                f"tok={rec['mean_tok_ok']} | log10(E)={eval_res['log10_evalue']}"
            )

    # Exact paired two-sided sign-flip tests (N=8 worlds)
    tests = {}
    print("\n=== PAIRED SIGN-FLIP TESTS (FIXED-BUDGET ACCURACY) ===")
    for t in TIERS:
        idx = {(r["world_id"], r["cond"]): r for r in merged[t]}
        for ca, cb in [
            ("T3_direct_teach", "T0_free"),
            ("T1_cue", "T0_free"),
            ("T3_direct_teach", "T1_cue"),
            ("T3_direct_teach", "C_flawed_hint"),
            ("T1_cue", "C_flawed_hint"),
            ("C_flawed_hint", "T0_free"),
        ]:
            da = [idx[(w, ca)]["acc"] - idx[(w, cb)]["acc"] for w in range(1, 9)]
            p_acc = fs.exact_paired_signflip_p(da)
            # Paired completion diff
            dc = [(1.0 if idx[(w, ca)]["ok"] else 0.0) - (1.0 if idx[(w, cb)]["ok"] else 0.0) for w in range(1, 9)]
            p_ok = fs.exact_paired_signflip_p(dc)
            tests[f"{t}:{ca}_minus_{cb}"] = {
                "mean_dacc": round(statistics.mean(da), 4),
                "exact_signflip_p_acc": round(p_acc, 5),
                "mean_dok": round(statistics.mean(dc), 4),
                "exact_signflip_p_ok": round(p_ok, 5),
                "raw_dacc": da,
            }
            print(f"  {t:10s} {ca:15s} - {cb:15s}: dAcc={statistics.mean(da):+.4f} (p={p_acc:.5f}) | dOK={statistics.mean(dc):+.3f} (p={p_ok:.5f})")

    # Tier comparisons on key conditions
    print("\n=== CROSS-TIER PAIRED SIGN-FLIP TESTS ===")
    for c in CONDS:
        for ta, tb in [("pro", "flash"), ("flash", "flash_lite"), ("pro", "flash_lite")]:
            ia = {r["world_id"]: r for r in merged[ta] if r["cond"] == c}
            ib = {r["world_id"]: r for r in merged[tb] if r["cond"] == c}
            da = [ia[w]["acc"] - ib[w]["acc"] for w in range(1, 9)]
            p_acc = fs.exact_paired_signflip_p(da)
            # Token ratio on mutually completed worlds
            tok_pairs = [(ia[w]["tokens"]["total_tokens"], ib[w]["tokens"]["total_tokens"]) for w in range(1, 9) if ia[w]["ok"] and ib[w]["ok"]]
            dtok = [a - b for a, b in tok_pairs] if tok_pairs else []
            p_tok = fs.exact_paired_signflip_p(dtok) if len(dtok) >= 4 else None
            tests[f"tier:{c}:{ta}_minus_{tb}"] = {
                "mean_dacc": round(statistics.mean(da), 4),
                "exact_signflip_p_acc": round(p_acc, 5),
                "n_both_ok_tok": len(tok_pairs),
                "mean_dtok_both_ok": round(statistics.mean(dtok), 1) if dtok else None,
                "p_tok": round(p_tok, 5) if p_tok is not None else None,
            }
            if c in ("T0_free", "T1_cue", "T3_direct_teach", "C_flawed_hint"):
                print(f"  {c:16s} {ta:10s} - {tb:10s}: dAcc={statistics.mean(da):+.4f} (p={p_acc:.5f}) | both_ok={len(tok_pairs)} dTok={tests[f'tier:{c}:{ta}_minus_{tb}']['mean_dtok_both_ok']} (p={p_tok})")

    (SCRATCH / "f1_v2_results_3tier.json").write_text(json.dumps({"manifest_sha256": manifest["manifest_sha256"], "tiers": merged}, ensure_ascii=False, indent=2), encoding="utf-8")
    (SCRATCH / "f1_v2_stats.json").write_text(json.dumps({"summary": summary, "paired_tests": tests}, ensure_ascii=False, indent=2), encoding="utf-8")
    print("\nSaved f1_v2_results_3tier.json and f1_v2_stats.json")


if __name__ == "__main__":
    main()
