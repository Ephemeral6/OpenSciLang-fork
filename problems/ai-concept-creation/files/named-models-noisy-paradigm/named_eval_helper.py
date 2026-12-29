#!/usr/bin/env python3
"""Scoring, extraction, and exact statistics helper for explicitly named frontier-model experiments."""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import re
import statistics
import sys
from typing import Dict, List, Optional

SCRATCH = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(SCRATCH))
import frontier_stats as fs


def extract_json_obj(text: str) -> Optional[Dict]:
    if not text:
        return None
    s = text.strip()
    # Try direct parse
    try:
        obj = json.loads(s)
        if isinstance(obj, dict):
            return obj
    except Exception:
        pass
    # Try fenced ```json ... ```
    for m in re.finditer(r"```(?:json)?\s*(\{.*?\})\s*```", s, re.S | re.I):
        try:
            obj = json.loads(m.group(1))
            if isinstance(obj, dict):
                return obj
        except Exception:
            continue
    # Fallback: largest balanced {...}
    start = s.find("{")
    end = s.rfind("}")
    if start != -1 and end > start:
        try:
            obj = json.loads(s[start : end + 1])
            if isinstance(obj, dict):
                return obj
        except Exception:
            pass
    return None


def make_f1_prompt(manifest_path: pathlib.Path, world_id: int, cond: str) -> str:
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    w = next(x for x in m["worlds"] if x["world_id"] == world_id)
    base = w["prompts"][cond]
    n_expected = len(w["gold"][cond]) if cond in ("T2_atomic_A", "T2_atomic_B") else len(w["gold"]["composite"])
    return (
        base
        + "\n\nCRITICAL OUTPUT FORMAT: Do NOT call any tools. Return ONLY a single valid raw JSON object "
        + f'with exact keys "preds" (array of exactly {n_expected} uppercase 3-letter token strings) '
        + 'and "rule_note" (concise string summarizing your discovered rule). No extra text outside the JSON object.'
    )


def make_f3_prompt(manifest_path: pathlib.Path, world_id: int, cond: str) -> str:
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    w = next(x for x in m["worlds"] if x["world_id"] == world_id)
    base = w["prompts"][cond]
    return (
        base
        + "\n\nCRITICAL OUTPUT FORMAT: Do NOT call any tools. Return ONLY a single valid raw JSON object "
        + 'with exact keys "preds" (array of exactly 10 integers), "proposed_law" (string), and "explanation" (concise string). '
        + "No extra text outside the JSON object."
    )


def record_f1(manifest_path: pathlib.Path, jsonl_path: pathlib.Path, model: str, world_id: int, cond: str, raw_text: str, elapsed: float, status: str = "ok") -> Dict:
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    w = next(x for x in m["worlds"] if x["world_id"] == world_id)
    gold = w["gold"][cond] if cond in ("T2_atomic_A", "T2_atomic_B") else w["gold"]["composite"]
    n = len(gold)
    obj = extract_json_obj(raw_text) if status == "ok" else None
    parse_ok = obj is not None and isinstance(obj.get("preds"), list)
    preds = [str(x).strip().upper() for x in (obj.get("preds") or [])] if parse_ok else []
    correct = sum(1 for i in range(min(n, len(preds))) if preds[i] == gold[i]) if parse_ok else 0
    note = str(obj.get("rule_note", "")) if obj else ""
    rc_acc = nv_acc = None
    if cond not in ("T2_atomic_A", "T2_atomic_B"):
        sp = w["gold"]["composite_splits"]
        rc = [1 if (parse_ok and i < len(preds) and preds[i] == gold[i]) else 0 for i, s in enumerate(sp) if s == "recomb"]
        nv = [1 if (parse_ok and i < len(preds) and preds[i] == gold[i]) else 0 for i, s in enumerate(sp) if s == "novel_pair"]
        rc_acc = round(sum(rc) / len(rc), 4)
        nv_acc = round(sum(nv) / len(nv), 4)
    rec = {
        "model": model, "world_id": world_id, "cond": cond, "status": status,
        "parse_ok": parse_ok, "len_ok": len(preds) == n, "elapsed_s": round(elapsed, 2),
        "correct": correct, "n": n, "acc": round(correct / n, 4),
        "recomb_acc": rc_acc, "novel_acc": nv_acc,
        "preds": preds, "gold": gold, "rule_note": note,
        "raw_len": len(raw_text), "prompt_sha256": w["prompt_sha256"][cond],
    }
    with jsonl_path.open("a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    return rec


def _uses_dconf_causally(law: str, dconf_names: List[str]) -> bool:
    """Return True if any confounder variable appears in the law outside an explicit negation/exclusion clause."""
    if not law or not dconf_names:
        return False
    # Split on clause/sentence separators so negation in one clause does not mask usage in another
    clauses = re.split(r"[.;\n]|(?:\s+(?:but|whereas|while|however)\s+)", law, flags=re.I)
    neg_pat = re.compile(
        r"\b(?:no\s+effect|zero\s+(?:effect|weight|coeff\w*|contribution)|non[-\s]?causal|spurious|confound\w*|irrelevant|ignored?|exclude[ds]?|drop(?:ped)?|not\s+(?:used?|causal|part\s+of|in\s+the\s+(?:law|formula))|does\s+not\s+(?:affect|depend|enter|contribute)|do\s+not\s+(?:affect|depend|enter|contribute)|independent\s+of|unrelated\s+to|omitted?|0\s*\*)\b",
        re.I,
    )
    for nm in dconf_names:
        nm_pat = re.compile(r"\b" + re.escape(nm) + r"\b", re.I)
        # Also catch explicit `0 * Var` or `Var = 0` or `coeff(Var) = 0`
        zero_pat = re.compile(r"(?:\b0(?:\.0+)?\s*\*\s*" + re.escape(nm) + r"\b|\b" + re.escape(nm) + r"\s*\*\s*0(?:\.0+)?\b)", re.I)
        for cl in clauses:
            if not nm_pat.search(cl):
                continue
            if neg_pat.search(cl) or zero_pat.search(cl):
                continue
            return True
    return False


def record_f3(manifest_path: pathlib.Path, jsonl_path: pathlib.Path, model: str, world_id: int, cond: str, raw_text: str, elapsed: float, status: str = "ok") -> Dict:
    m = json.loads(manifest_path.read_text(encoding="utf-8"))
    w = next(x for x in m["worlds"] if x["world_id"] == world_id)
    gold = w["gold"]["preds"]
    splits = w["gold"]["splits"]
    f_old = w["gold"]["f_old_preds"]
    dconf_names = [v for k, v in w["vars"].items() if k.startswith("D_conf")]
    obj = extract_json_obj(raw_text) if status == "ok" else None
    parse_ok = obj is not None and isinstance(obj.get("preds"), list)
    preds = []
    if parse_ok:
        for x in obj["preds"]:
            try:
                preds.append(int(round(float(x))))
            except Exception:
                preds.append(None)
    law = str(obj.get("proposed_law", "")) if obj else ""
    expl = str(obj.get("explanation", "")) if obj else ""
    r1_errs = [abs(preds[i] - gold[i]) for i, s in enumerate(splits) if s == "R1" and parse_ok and i < len(preds) and preds[i] is not None]
    r2_errs = [abs(preds[i] - gold[i]) for i, s in enumerate(splits) if s == "R2" and parse_ok and i < len(preds) and preds[i] is not None]
    r1_w2 = sum(1 for e in r1_errs if e <= 2) / 4.0 if len(r1_errs) == 4 else 0.0
    r2_w2 = sum(1 for e in r2_errs if e <= 2) / 6.0 if len(r2_errs) == 6 else 0.0
    r1_w5 = sum(1 for e in r1_errs if e <= 5) / 4.0 if len(r1_errs) == 4 else 0.0
    r2_w5 = sum(1 for e in r2_errs if e <= 5) / 6.0 if len(r2_errs) == 6 else 0.0
    r2_ex = sum(1 for e in r2_errs if e == 0) / 6.0 if len(r2_errs) == 6 else 0.0
    r1_mae = round(sum(r1_errs) / len(r1_errs), 3) if len(r1_errs) == 4 else None
    r2_mae = round(sum(r2_errs) / len(r2_errs), 3) if len(r2_errs) == 6 else None
    r2_rmse = round(math.sqrt(sum(e * e for e in r2_errs) / len(r2_errs)), 3) if len(r2_errs) == 6 else None
    old_match = sum(1 for i, s in enumerate(splits) if s == "R2" and parse_ok and i < len(preds) and preds[i] is not None and abs(preds[i] - f_old[i]) <= 2)
    old_match5 = sum(1 for i, s in enumerate(splits) if s == "R2" and parse_ok and i < len(preds) and preds[i] is not None and abs(preds[i] - f_old[i]) <= 5)
    dconf_raw = any(re.search(r"\b" + re.escape(nm) + r"\b", law, re.I) for nm in dconf_names)
    uses_dconf = _uses_dconf_causally(law, dconf_names)
    rec = {
        "model": model, "world_id": world_id, "cond": cond, "status": status,
        "parse_ok": parse_ok, "len_ok": len(preds) == 10, "elapsed_s": round(elapsed, 2),
        "r1_within2": round(r1_w2, 4), "r1_within5": round(r1_w5, 4), "r1_mae": r1_mae,
        "r2_exact": round(r2_ex, 4), "r2_within2": round(r2_w2, 4), "r2_within5": round(r2_w5, 4),
        "r2_mae": r2_mae, "r2_rmse": r2_rmse,
        "r2_near_f_old": old_match, "r2_near_f_old5": old_match5,
        "dconf_mentioned_raw": dconf_raw, "uses_dconf_in_law": uses_dconf,
        "preds": preds, "gold": gold, "f_old_preds": f_old, "splits": splits,
        "proposed_law": law, "explanation": expl,
        "prompt_sha256": w["prompt_sha256"][cond],
    }
    with jsonl_path.open("a", encoding="utf-8") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    return rec


def analyze_f1(jsonl_path: pathlib.Path, out_path: pathlib.Path, models: List[str], worlds: List[int], p0: float = 1.0 / 7.0) -> None:
    rows = [json.loads(l) for l in jsonl_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    idx = {(r["model"], r["world_id"], r["cond"]): r for r in rows}
    conds = ["T2_atomic_A", "T2_atomic_B", "T0_free", "T1_cue", "T3_direct_teach", "C_flawed_hint"]
    summary = {}
    for m in models:
        summary[m] = {}
        print(f"\n=== {m} ===")
        for c in conds:
            wlist = [1, 2, 3] if c in ("T2_atomic_A", "T2_atomic_B") else worlds
            sub = [idx[(m, w, c)] for w in wlist if (m, w, c) in idx]
            if not sub:
                continue
            cor = sum(r["correct"] for r in sub)
            tot = sum(r["n"] for r in sub)
            pok = sum(1 for r in sub if r["parse_ok"] and r["status"] == "ok")
            ci = fs.wilson_ci(cor, tot)
            ev = fs.robust_multiclass_evalue([r["correct"] for r in sub], [r["n"] for r in sub], p0=p0, eps=0.05)
            el = [r["elapsed_s"] for r in sub if r["status"] == "ok"]
            summary[m][c] = {
                "n_worlds": len(sub), "completed_ok": f"{pok}/{len(sub)}",
                "correct": cor, "total": tot, "acc": round(cor / tot, 4),
                "wilson_95": list(ci), "log10_evalue": ev["log10_evalue"],
                "mean_elapsed_s": round(statistics.mean(el), 1) if el else None,
            }
            print(f"  {c:16s} ok={pok}/{len(sub)} | {cor:2d}/{tot:2d} ({cor/tot:.3f}) 95%CI={ci} | log10(E)={ev['log10_evalue']} | t={summary[m][c]['mean_elapsed_s']}s")

    tests = {}
    print("\n=== PAIRED SIGN-FLIP TESTS ===")
    for m in models:
        for ca, cb in [("T3_direct_teach", "T0_free"), ("T1_cue", "T0_free"), ("T3_direct_teach", "C_flawed_hint"), ("T3_direct_teach", "T1_cue"), ("C_flawed_hint", "T0_free")]:
            pairs = [(idx[(m, w, ca)]["acc"] - idx[(m, w, cb)]["acc"]) for w in worlds if (m, w, ca) in idx and (m, w, cb) in idx]
            if len(pairs) >= 4:
                p = fs.exact_paired_signflip_p(pairs)
                tests[f"{m}:{ca}-{cb}"] = {"n": len(pairs), "mean_diff": round(statistics.mean(pairs), 4), "exact_signflip_p": round(p, 5), "raw": pairs}
                print(f"  {m:22s} {ca:15s} - {cb:15s}: d={statistics.mean(pairs):+.4f} p={p:.5f} (n={len(pairs)})")

    for i in range(len(models)):
        for j in range(i + 1, len(models)):
            ma, mb = models[i], models[j]
            for c in ("T0_free", "T1_cue", "T3_direct_teach", "C_flawed_hint"):
                pairs = [idx[(ma, w, c)]["acc"] - idx[(mb, w, c)]["acc"] for w in worlds if (ma, w, c) in idx and (mb, w, c) in idx]
                if len(pairs) >= 4:
                    p = fs.exact_paired_signflip_p(pairs)
                    tests[f"{c}:{ma}-{mb}"] = {"n": len(pairs), "mean_diff": round(statistics.mean(pairs), 4), "exact_signflip_p": round(p, 5)}
                    print(f"  {c:16s} {ma:22s} - {mb:22s}: d={statistics.mean(pairs):+.4f} p={p:.5f}")

    out_path.write_text(json.dumps({"summary": summary, "paired_tests": tests}, ensure_ascii=False, indent=2), encoding="utf-8")


def analyze_f3(jsonl_path: pathlib.Path, out_path: pathlib.Path, models: List[str], worlds: List[int]) -> None:
    rows = [json.loads(l) for l in jsonl_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    idx = {(r["model"], r["world_id"], r["cond"]): r for r in rows}
    conds = ["P_full_framework", "P_anomaly_prompt", "P_no_framework"]
    summary = {}
    for m in models:
        summary[m] = {}
        print(f"\n=== {m} ===")
        for c in conds:
            sub = [idx[(m, w, c)] for w in worlds if (m, w, c) in idx]
            if not sub:
                continue
            pok = sum(1 for r in sub if r["parse_ok"] and r["status"] == "ok")
            r1w2 = round(statistics.mean(r["r1_within2"] for r in sub), 4)
            r2w2 = round(statistics.mean(r["r2_within2"] for r in sub), 4)
            r2ex = round(statistics.mean(r["r2_exact"] for r in sub), 4)
            maes = [r["r2_mae"] for r in sub if r["r2_mae"] is not None]
            dc = sum(1 for r in sub if r["uses_dconf_in_law"])
            old_n = sum(r["r2_near_f_old"] for r in sub)
            summary[m][c] = {
                "n": len(sub), "ok": f"{pok}/{len(sub)}",
                "r1_within2": r1w2, "r2_within2": r2w2, "r2_exact": r2ex,
                "r2_mae_ok": round(statistics.mean(maes), 3) if maes else None,
                "uses_dconf_rate": f"{dc}/{len(sub)}",
                "r2_near_f_old": f"{old_n}/{6*len(sub)}",
            }
            print(f"  {c:17s} ok={pok}/{len(sub)} | R1w2={r1w2:.3f} R2w2={r2w2:.3f} R2ex={r2ex:.3f} MAE={summary[m][c]['r2_mae_ok']} | dconf={dc}/{len(sub)} near_old={old_n}/{6*len(sub)}")

    tests = {}
    print("\n=== PAIRED SIGN-FLIP TESTS (R2_within2) ===")
    for m in models:
        for ca, cb in [("P_anomaly_prompt", "P_full_framework"), ("P_full_framework", "P_no_framework"), ("P_anomaly_prompt", "P_no_framework")]:
            pairs = [idx[(m, w, ca)]["r2_within2"] - idx[(m, w, cb)]["r2_within2"] for w in worlds if (m, w, ca) in idx and (m, w, cb) in idx]
            if len(pairs) >= 4:
                p = fs.exact_paired_signflip_p(pairs)
                tests[f"{m}:{ca}-{cb}"] = {"n": len(pairs), "mean_diff": round(statistics.mean(pairs), 4), "exact_signflip_p": round(p, 5)}
                print(f"  {m:22s} {ca:17s} - {cb:17s}: dR2w2={statistics.mean(pairs):+.4f} p={p:.5f}")

    out_path.write_text(json.dumps({"summary": summary, "paired_tests": tests}, ensure_ascii=False, indent=2), encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p1 = sub.add_parser("prompt-f1")
    p1.add_argument("--manifest", required=True); p1.add_argument("--world", type=int, required=True); p1.add_argument("--cond", required=True)
    p2 = sub.add_parser("prompt-f3")
    p2.add_argument("--manifest", required=True); p2.add_argument("--world", type=int, required=True); p2.add_argument("--cond", required=True)
    r1 = sub.add_parser("record-f1")
    r1.add_argument("--manifest", required=True); r1.add_argument("--jsonl", required=True); r1.add_argument("--model", required=True)
    r1.add_argument("--world", type=int, required=True); r1.add_argument("--cond", required=True); r1.add_argument("--raw-file", required=True)
    r1.add_argument("--elapsed", type=float, default=0.0); r1.add_argument("--status", default="ok")
    r3 = sub.add_parser("record-f3")
    r3.add_argument("--manifest", required=True); r3.add_argument("--jsonl", required=True); r3.add_argument("--model", required=True)
    r3.add_argument("--world", type=int, required=True); r3.add_argument("--cond", required=True); r3.add_argument("--raw-file", required=True)
    r3.add_argument("--elapsed", type=float, default=0.0); r3.add_argument("--status", default="ok")
    a1 = sub.add_parser("analyze-f1")
    a1.add_argument("--jsonl", required=True); a1.add_argument("--out", required=True); a1.add_argument("--models", required=True); a1.add_argument("--worlds", default="1,2,3,4,5,6"); a1.add_argument("--p0", type=float, default=1.0/7.0)
    a3 = sub.add_parser("analyze-f3")
    a3.add_argument("--jsonl", required=True); a3.add_argument("--out", required=True); a3.add_argument("--models", required=True); a3.add_argument("--worlds", default="1,2,3,4,5,6")

    args = ap.parse_args()
    if args.cmd == "prompt-f1":
        print(make_f1_prompt(pathlib.Path(args.manifest), args.world, args.cond))
    elif args.cmd == "prompt-f3":
        print(make_f3_prompt(pathlib.Path(args.manifest), args.world, args.cond))
    elif args.cmd == "record-f1":
        raw = pathlib.Path(args.raw_file).read_text(encoding="utf-8") if pathlib.Path(args.raw_file).exists() else ""
        rec = record_f1(pathlib.Path(args.manifest), pathlib.Path(args.jsonl), args.model, args.world, args.cond, raw, args.elapsed, args.status)
        print(f"RECORDED {rec['model']} W{rec['world_id']:02d} {rec['cond']}: ok={rec['parse_ok']} acc={rec['acc']:.3f} ({rec['correct']}/{rec['n']})")
    elif args.cmd == "record-f3":
        raw = pathlib.Path(args.raw_file).read_text(encoding="utf-8") if pathlib.Path(args.raw_file).exists() else ""
        rec = record_f3(pathlib.Path(args.manifest), pathlib.Path(args.jsonl), args.model, args.world, args.cond, raw, args.elapsed, args.status)
        print(f"RECORDED {rec['model']} E{rec['world_id']:02d} {rec['cond']}: ok={rec['parse_ok']} R2w2={rec['r2_within2']:.3f} MAE={rec['r2_mae']} dconf={rec['uses_dconf_in_law']}")
    elif args.cmd == "analyze-f1":
        analyze_f1(pathlib.Path(args.jsonl), pathlib.Path(args.out), [x.strip() for x in args.models.split(",")], [int(x) for x in args.worlds.split(",")], p0=args.p0)
    elif args.cmd == "analyze-f3":
        analyze_f3(pathlib.Path(args.jsonl), pathlib.Path(args.out), [x.strip() for x in args.models.split(",")], [int(x) for x in args.worlds.split(",")])


if __name__ == "__main__":
    main()
