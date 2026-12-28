"""Score the ai-critic pilot. Run: python -I analyse.py DATADIR [DATADIR ...]
Reads DATADIR/key.json and DATADIR/answers.jsonl (or DATADIR/raw/); several folders are pooled.
Standard library only.
"""
import json
import math
import os
import re
import sys
from collections import defaultdict

# Only the final answer lines count, e.g. "VERDICT: ERROR" or "**STEP:** 3".
# (The first version matched "step (4)" inside REASON text; fixed after the first look.)
VERDICT = re.compile(r"^[\s*#>_-]*VERDICT[\s*_]*:[\s*_]*(NO_ERROR|ERROR)", re.I | re.M)
STEP = re.compile(r"^[\s*#>_-]*STEP[\s*_]*:[\s*_]*\(?(\d+|NONE)", re.I | re.M)


def parse(ans):
    if not ans:
        return None, None
    v, s = VERDICT.findall(ans), STEP.findall(ans)
    if not v:
        return None, None
    verdict = v[-1].upper()
    step = s[-1].upper() if s else "NONE"
    return verdict, (int(step) if step.isdigit() else None)


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 2
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def sign_test(pos, neg):
    n = pos + neg
    if n == 0:
        return 1.0
    k = min(pos, neg)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)


def load(d):
    """All runs of one batch: DATADIR/answers.jsonl (pack.py), else DATADIR/raw/."""
    path = os.path.join(d, "answers.jsonl")
    if os.path.exists(path):
        return [json.loads(line) for line in open(path, encoding="utf-8")]
    runs = []
    for cond in sorted(os.listdir(os.path.join(d, "raw"))):
        for fn in sorted(os.listdir(os.path.join(d, "raw", cond))):
            runs.append(dict(file=fn, **json.load(open(os.path.join(d, "raw", cond, fn), encoding="utf-8"))))
    return runs


def main(dirs):
    key = {}
    runs = defaultdict(list)   # (cond, item) -> list of (verdict, step) for ok runs
    fails = defaultdict(int)
    cost = defaultdict(float)
    toks = defaultdict(int)
    for d in dirs:
        key.update({k["id"]: k for k in json.load(open(os.path.join(d, "key.json"), encoding="utf-8"))})
    for d in dirs:
        for r in load(d):
            cond, fn = r["condition"], r["file"]
            cost[cond] += r.get("cost_usd") or 0
            u = r.get("usage") or {}
            toks[cond] += sum(u.get(k) or 0 for k in ("input_tokens", "cache_creation_input_tokens",
                                                       "cache_read_input_tokens", "output_tokens"))
            if not r["ok"]:
                fails[cond] += 1
                continue
            runs[(cond, r["item"])].append(parse(r["answer"]) + (fn,))
    conds = sorted({c for c, _ in runs})
    err = [i for i in key if not key[i]["correct"]]
    cor = [i for i in key if key[i]["correct"]]

    def det(v, s, i):
        return v == "ERROR" and s == key[i]["error_step"]

    print("== 1. Detection (error items, exact step) and false alarms (correct items)")
    print("%-15s %-22s %-22s %s" % ("condition", "detected", "false alarms", "unparsed/failed  cost USD  tokens"))
    rate = {}
    for c in conds:
        dk = sum(det(v, s, i) for i in err for v, s, _ in runs[(c, i)])
        dn = sum(len(runs[(c, i)]) for i in err)
        fk = sum(v == "ERROR" for i in cor for v, s, _ in runs[(c, i)])
        fn_ = sum(len(runs[(c, i)]) for i in cor)
        unp = sum(v is None for i in key for v, s, _ in runs[(c, i)])
        rate[c] = (dk, dn, fk, fn_)
        lo, hi = wilson(dk, dn)
        lo2, hi2 = wilson(fk, fn_)
        print("%-15s %3d/%-3d [%.2f,%.2f]   %3d/%-3d [%.2f,%.2f]   %d/%d   %8.3f  %d" % (
            c, dk, dn, lo, hi, fk, fn_, lo2, hi2, unp, fails[c], cost[c], toks[c]))

    print("\n== Per item: share of runs flagging ERROR (planted step in brackets)")
    print("item  key   " + " ".join("%-9s" % c.replace("recheck", "rchk").replace("critic", "crit")
                                    .replace("plain", "pl")[:9] for c in conds))
    for i in sorted(key):
        k = key[i]
        cells = []
        for c in conds:
            rs = runs[(c, i)]
            if k["correct"]:
                cells.append("%d/%d" % (sum(v == "ERROR" for v, s, _ in rs), len(rs)))
            else:
                cells.append("%d/%d" % (sum(det(v, s, i) for v, s, _ in rs), len(rs)))
        print("%s  %-5s " % (i, "C" if k["correct"] else "E@%d" % k["error_step"]) +
              " ".join("%-9s" % x for x in cells))

    print("\n== Error items flagged ERROR at a step other than the planted one")
    for c in conds:
        for i in err:
            for v, s, fn in runs[(c, i)]:
                if v == "ERROR" and s != key[i]["error_step"]:
                    print(" ", c, fn, "flagged step", s, "planted", key[i]["error_step"])

    stage1 = [c for c in ("plain_haiku", "plain_sonnet", "plain_gpt") if c in conds]
    missed = [i for i in err if not any(det(v, s, i) for c in stage1 for v, s, _ in runs[(c, i)])]
    print("\n== 2. Error items missed by all stage-1 readers (%s): %s" % ("+".join(stage1), missed or "none"))
    for c in conds:
        if c.startswith(("critic", "recheck")) and missed:
            k = sum(det(v, s, i) for i in missed for v, s, _ in runs[(c, i)])
            n = sum(len(runs[(c, i)]) for i in missed)
            print("  %-15s detected %d/%d runs on these items" % (c, k, n))
    fa_union = [i for i in cor if any(v == "ERROR" for c in stage1 for v, s, _ in runs[(c, i)])]
    print("  correct items flagged by at least one stage-1 reader:", fa_union or "none")

    print("\n== 3. Paired per item, critic minus recheck (mean over replicates)")
    for m in ("haiku", "sonnet", "gpt"):
        a, b = "critic_" + m, "recheck_" + m
        if a not in conds or b not in conds:
            continue
        for label, items, f in (("detection on error items", err, lambda v, s, i: det(v, s, i)),
                                ("false alarm on correct items", cor, lambda v, s, i: v == "ERROR")):
            pos = neg = 0
            diff = 0.0
            for i in items:
                ra, rb = runs[(a, i)], runs[(b, i)]
                if not ra or not rb:
                    continue
                x = sum(f(v, s, i) for v, s, _ in ra) / len(ra) - sum(f(v, s, i) for v, s, _ in rb) / len(rb)
                diff += x
                pos += x > 1e-9
                neg += x < -1e-9
            print("  %-7s %-30s mean diff %+.3f per item; items +%d / -%d; sign test p = %.3f" % (
                m, label, diff / len(items), pos, neg, sign_test(pos, neg)))


if __name__ == "__main__":
    main(sys.argv[1:])
