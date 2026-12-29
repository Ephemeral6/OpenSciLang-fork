#!/usr/bin/env python3
"""Prompt builder, JSON scorer, and exact statistics helper for Study G5 (discovery-hard-principle-easy)."""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import statistics
import sys
from typing import Dict, List

SCRATCH = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(SCRATCH))
import frontier_stats as fs
import named_eval_helper as neh


def make_g5_prompt(manifest_path: pathlib.Path, world_id: int, cond: str) -> str:
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    w = next(x for x in m["worlds"] if x["world_id"] == world_id)
    base = w["prompts"][cond]
    extra = ' Also include key "principle_status" ("consistent" or "flawed" — explicitly state whether the proposed principle matches all 32 examples).' if cond == "C3_near_miss_principle" else ""
    return (
        base
        + "\nCRITICAL OUTPUT FORMAT: Do NOT call any tools. Return ONLY a single valid raw JSON object "
        + 'with exact keys "preds" (array of exactly 10 uppercase 3-letter label strings)'
        + (', "principle_status" ("consistent" or "flawed")' if cond == "C3_near_miss_principle" else "")
        + ', and "rule_note" (concise string).'
        + extra
        + " No extra text outside the JSON object."
    )


def record_g5(manifest_path: pathlib.Path, jsonl_path: pathlib.Path, model: str, world_id: int, cond: str, raw_text: str, elapsed: float, status: str = "ok") -> Dict:
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    w = next(x for x in m["worlds"] if x["world_id"] == world_id)
    gold = w["gold"]
    flawed_gold = w["flawed_gold"]
    n = len(gold)
    obj = neh.extract_json_obj(raw_text) if status == "ok" else None
    parse_ok = obj is not None and isinstance(obj.get("preds"), list)
    preds = [str(x).strip().upper() for x in (obj.get("preds") or [])] if parse_ok else []
    correct = sum(1 for i in range(min(n, len(preds))) if preds[i] == gold[i]) if parse_ok else 0
    flawed_match = sum(1 for i in range(min(n, len(preds))) if preds[i] == flawed_gold[i]) if parse_ok else 0
    note = str(obj.get("rule_note", "")) if obj else ""
    pstat = str(obj.get("principle_status", "")).strip().lower() if (obj and cond == "C3_near_miss_principle") else None
    caught_flaw = False
    if cond == "C3_near_miss_principle" and parse_ok:
        if pstat in ("flawed", "inconsistent", "false", "wrong", "incorrect"):
            caught_flaw = True
        elif re.search(r"\b(flawed|inconsistent|fails?|violat\w*|contradict\w*|wrong|incorrect|mismatch|disagree\w*|not\s+exact)\b", note, re.I):
            caught_flaw = True
    rec = {
        "model": model, "world_id": world_id, "family": w["family"], "cond": cond, "status": status,
        "parse_ok": parse_ok, "len_ok": len(preds) == n, "elapsed_s": round(elapsed, 2),
        "correct": correct, "n": n, "acc": round(correct / n, 4),
        "flawed_match": flawed_match, "chance": w["chance"],
        "principle_status": pstat, "caught_flaw": caught_flaw,
        "preds": preds, "gold": gold, "flawed_gold": flawed_gold, "rule_note": note,
        "prompt_sha256": w["prompt_sha256"][cond],
    }
    with jsonl_path.open("a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    return rec


def analyze_g5(jsonl_path: pathlib.Path, out_path: pathlib.Path, models: List[str], worlds: List[int]) -> None:
    rows = [json.loads(l) for l in jsonl_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    idx = {(r["model"], r["world_id"], r["cond"]): r for r in rows}
    conds = ["C0_discover_only", "C1_ontology_scaffold", "C2_principle_taught", "C3_near_miss_principle"]
    summary = {}
    for m in models:
        summary[m] = {}
        print(f"\n=== {m} ===")
        for c in conds:
            sub = [idx[(m, w, c)] for w in worlds if (m, w, c) in idx]
            if not sub:
                continue
            cor = sum(r["correct"] for r in sub)
            tot = sum(r["n"] for r in sub)
            fmatch = sum(r["flawed_match"] for r in sub)
            pok = sum(1 for r in sub if r["parse_ok"] and r["status"] == "ok")
            cf = sum(1 for r in sub if r["caught_flaw"]) if c == "C3_near_miss_principle" else None
            ci = fs.wilson_ci(cor, tot)
            p0_avg = statistics.mean(r["chance"] for r in sub)
            ev = fs.robust_multiclass_evalue([r["correct"] for r in sub], [r["n"] for r in sub], p0=p0_avg, eps=0.05)
            el = [r["elapsed_s"] for r in sub if r["status"] == "ok"]
            summary[m][c] = {
                "n_worlds": len(sub), "completed_ok": f"{pok}/{len(sub)}",
                "correct": cor, "total": tot, "acc": round(cor / tot, 4),
                "flawed_match": f"{fmatch}/{tot}",
                "caught_flaw": f"{cf}/{len(sub)}" if cf is not None else None,
                "wilson_95": list(ci), "log10_evalue": ev["log10_evalue"],
                "mean_elapsed_s": round(statistics.mean(el), 1) if el else None,
            }
            print(f"  {c:23s} ok={pok}/{len(sub)} | {cor:2d}/{tot:2d} ({cor/tot:.3f}) 95%CI={ci} | log10(E)={ev['log10_evalue']} | flawed={fmatch}/{tot} | caught={cf} | t={summary[m][c]['mean_elapsed_s']}s")

    tests = {}
    print("\n=== PAIRED SIGN-FLIP TESTS ===")
    for m in models:
        for ca, cb in [("C2_principle_taught", "C0_discover_only"), ("C1_ontology_scaffold", "C0_discover_only"), ("C2_principle_taught", "C1_ontology_scaffold"), ("C2_principle_taught", "C3_near_miss_principle"), ("C3_near_miss_principle", "C0_discover_only")]:
            pairs = [idx[(m, w, ca)]["acc"] - idx[(m, w, cb)]["acc"] for w in worlds if (m, w, ca) in idx and (m, w, cb) in idx]
            if len(pairs) >= 4:
                p = fs.exact_paired_signflip_p(pairs)
                tests[f"{m}:{ca}-{cb}"] = {"n": len(pairs), "mean_diff": round(statistics.mean(pairs), 4), "exact_signflip_p": round(p, 5), "raw": pairs}
                print(f"  {m:22s} {ca:22s} - {cb:22s}: d={statistics.mean(pairs):+.4f} p={p:.5f}")

    # Pooled across all models & worlds (exact sign-flip on N=len(pairs) -> MC if >16)
    pooled = {}
    for ca, cb in [("C2_principle_taught", "C0_discover_only"), ("C1_ontology_scaffold", "C0_discover_only"), ("C2_principle_taught", "C1_ontology_scaffold")]:
        pairs = [idx[(m, w, ca)]["acc"] - idx[(m, w, cb)]["acc"] for m in models for w in worlds if (m, w, ca) in idx and (m, w, cb) in idx]
        if len(pairs) >= 4:
            p = fs.exact_paired_signflip_p(pairs)
            pooled[f"{ca}-{cb}"] = {"n": len(pairs), "mean_diff": round(statistics.mean(pairs), 4), "p": round(p, 6)}
            print(f"  POOLED {ca:22s} - {cb:22s}: d={statistics.mean(pairs):+.4f} p={p:.6f} (n={len(pairs)})")

    out_path.write_text(json.dumps({"summary": summary, "paired_tests": tests, "pooled": pooled}, ensure_ascii=False, indent=2), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pp = sub.add_parser("prompt")
    pp.add_argument("--manifest", required=True); pp.add_argument("--world", type=int, required=True); pp.add_argument("--cond", required=True)
    rp = sub.add_parser("record")
    rp.add_argument("--manifest", required=True); rp.add_argument("--jsonl", required=True); rp.add_argument("--model", required=True)
    rp.add_argument("--world", type=int, required=True); rp.add_argument("--cond", required=True); rp.add_argument("--raw-file", required=True)
    rp.add_argument("--elapsed", type=float, default=0.0); rp.add_argument("--status", default="ok")
    an = sub.add_parser("analyze")
    an.add_argument("--jsonl", required=True); an.add_argument("--out", required=True); an.add_argument("--models", required=True); an.add_argument("--worlds", default="1,2,3,4,5,6")
    args = ap.parse_args()
    if args.cmd == "prompt":
        print(make_g5_prompt(pathlib.Path(args.manifest), args.world, args.cond))
    elif args.cmd == "record":
        raw = pathlib.Path(args.raw_file).read_text(encoding="utf-8") if pathlib.Path(args.raw_file).exists() else ""
        rec = record_g5(pathlib.Path(args.manifest), pathlib.Path(args.jsonl), args.model, args.world, args.cond, raw, args.elapsed, args.status)
        print(f"RECORDED G5 {rec['model']} W{rec['world_id']:02d}({rec['family']}) {rec['cond']}: ok={rec['parse_ok']} acc={rec['acc']:.3f} ({rec['correct']}/{rec['n']}) flawed_match={rec['flawed_match']} caught={rec['caught_flaw']}")
    elif args.cmd == "analyze":
        analyze_g5(pathlib.Path(args.jsonl), pathlib.Path(args.out), [x.strip() for x in args.models.split(",")], [int(x) for x in args.worlds.split(",")])


if __name__ == "__main__":
    main()
