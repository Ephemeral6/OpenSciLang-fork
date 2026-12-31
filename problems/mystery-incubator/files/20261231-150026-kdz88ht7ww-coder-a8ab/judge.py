"""Deterministic Hard Judge for Proto-Elamite Arithmetic Reconciliation."""
import argparse
import importlib.util
import json
import random
import sys
from collections import Counter
from pathlib import Path

ENV_DIR = Path(__file__).resolve().parent


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location("candidate_heuristic", str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--split", choices=["dev", "blind_test"], default="dev")
    ap.add_argument("--replay-out", default=None)
    args = ap.parse_args()

    data_file = ENV_DIR / "data" / (f"{args.split}.json")
    tablets = json.loads(data_file.read_text(encoding="utf-8"))
    mod = load_module(Path(args.candidate))

    n = len(tablets)
    balanced_nontrivial = 0
    balanced_trivial = 0
    sys_counts = Counter()
    unbalanced_examples = []

    for tab in tablets:
        res = mod.reconcile_tablet(list(tab["obverse"]), list(tab["reverse"]))
        bal = bool(res.get("balanced", False))
        nt = bool(res.get("nontrivial", False))
        ov = float(res.get("obverse_total", 0) or 0)
        rv = float(res.get("reverse_total", 0) or 0)
        valid_match = bal and ov > 0 and rv > 0 and abs(ov - rv) <= 1e-6 * max(1.0, abs(rv))
        if valid_match and nt:
            balanced_nontrivial += 1
            sys_counts[str(res.get("system", "unknown"))] += 1
        elif valid_match:
            balanced_trivial += 1
        else:
            if len(unbalanced_examples) < 6 and args.split == "dev":
                unbalanced_examples.append({
                    "obv_lines": len(tab["obverse"]),
                    "rev_lines": len(tab["reverse"]),
                    "obv_sample": tab["obverse"][:3],
                    "rev_sample": tab["reverse"][:2],
                })

    # Deterministic 200 mismatched pairs negative control
    rng = random.Random(20261231 if args.split == "dev" else 20270101)
    n_neg = min(200, n * (n - 1))
    fp_nontrivial = 0
    for _ in range(n_neg):
        i = rng.randrange(n)
        j = rng.randrange(n)
        while j == i:
            j = rng.randrange(n)
        res = mod.reconcile_tablet(list(tablets[i]["obverse"]), list(tablets[j]["reverse"]))
        bal = bool(res.get("balanced", False))
        nt = bool(res.get("nontrivial", False))
        ov = float(res.get("obverse_total", 0) or 0)
        rv = float(res.get("reverse_total", 0) or 0)
        if bal and nt and ov > 0 and rv > 0 and abs(ov - rv) <= 1e-6 * max(1.0, abs(rv)):
            fp_nontrivial += 1

    real_rate = balanced_nontrivial / max(1, n)
    fp_rate = fp_nontrivial / max(1, n_neg)
    score = round(real_rate - 5.0 * fp_rate, 6)
    passed_gates = (fp_rate <= 0.015) and (real_rate > 0.0)

    out = {
        "score": score,
        "passed_gates": passed_gates,
        "diagnostics": {
            "split": args.split,
            "total_tablets": n,
            "balanced_nontrivial": balanced_nontrivial,
            "balanced_trivial": balanced_trivial,
            "real_nontrivial_rate": round(real_rate, 5),
            "mismatch_fp_count": fp_nontrivial,
            "mismatch_fp_total": n_neg,
            "mismatch_fp_rate": round(fp_rate, 5),
            "system_counts": dict(sys_counts),
            "sample_unbalanced": unbalanced_examples,
        },
    }

    if args.replay_out and args.split == "dev":
        lines = [
            f"# Proto-Elamite Failure Replay (dev: {balanced_nontrivial}/{n} = {real_rate:.4f}, mismatch FP={fp_nontrivial}/{n_neg})",
            "",
            "## System Breakdown",
            f"- {dict(sys_counts)}",
            "",
            "## Top Unbalanced Tablets (first 12 — inspect exact accounting structure, signs, and damage!)",
        ]
        shown = 0
        for idx, tab in enumerate(tablets):
            res = mod.reconcile_tablet(list(tab["obverse"]), list(tab["reverse"]))
            ov = float(res.get("obverse_total", 0) or 0)
            rv = float(res.get("reverse_total", 0) or 0)
            ok = bool(res.get("balanced")) and bool(res.get("nontrivial")) and ov > 0 and rv > 0 and abs(ov - rv) <= 1e-6 * max(1.0, abs(rv))
            if not ok:
                lines.append(f"### Dev Case #{idx} (obv={len(tab['obverse'])} lines, rev={len(tab['reverse'])} lines)")
                lines.append("- Obverse: " + " | ".join(tab["obverse"][:6]))
                lines.append("- Reverse: " + " | ".join(tab["reverse"][:4]))
                lines.append(f"- Heuristic returned: `{res.get('rule_desc', '')}` (obv={ov}, rev={rv})")
                shown += 1
                if shown >= 12:
                    break
        Path(args.replay_out).write_text("\n".join(lines), encoding="utf-8")

    print(json.dumps(out, ensure_ascii=False))


if __name__ == "__main__":
    main()
