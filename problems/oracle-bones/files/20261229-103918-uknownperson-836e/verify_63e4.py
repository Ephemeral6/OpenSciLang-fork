"""Independent verification script for oracle-bones/20261226-102148-gavinnull-63e4.
Reads problems/oracle-bones/data/corpus.json directly without importing or running
author-supplied attachments or repo tool scoring functions.
Usage (from repo root, single-threaded):
  python verify_63e4.py counts
  python verify_63e4.py sets12
  python verify_63e4.py seeds310
  python verify_63e4.py fresh [START_IDX] [END_IDX]
  python verify_63e4.py nodedup
"""
from collections import Counter
import json
import math
from pathlib import Path
import random
import sys
import time

DATA_PATH = Path("problems/oracle-bones/data/corpus.json")
MASK = "◎"
SIZES = (1, 2, 4, 8)
SAME_THRESH = 0.6


def load_corpus():
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


def is_kind(tok, deciphered):
    if tok == "□":
        return False
    return len(tok) == 1 if deciphered else tok.startswith("[")


def wilson_ci(right, n_total, eff_n):
    z = 1.96
    m = min(eff_n, n_total)
    p = right / n_total
    denom = 1.0 + z * z / m
    center = (p + z * z / (2.0 * m)) / denom
    half = z * math.sqrt(p * (1.0 - p) / m + z * z / (4.0 * m * m)) / denom
    return center - half, center + half


def build_usages(corpus, deciphered, dedup=True):
    raw = {}
    for piece, lines in corpus:
        for line in lines:
            seen = set()
            for tok in line:
                if tok in seen or not is_kind(tok, deciphered):
                    continue
                seen.add(tok)
                masked = [MASK if x == tok else x for x in line]
                wset = frozenset(masked) - {"□", MASK}
                raw.setdefault(tok, []).append((piece, masked, wset))
    if not dedup:
        return raw
    kept_all = {}
    for tok, rows in raw.items():
        kept = []
        for piece, masked, wset in rows:
            lw = len(wset)
            dup = False
            for kp, _, kw in kept:
                if piece == kp:
                    dup = True
                    break
                lk = len(kw)
                if lw < SAME_THRESH * lk or lk < SAME_THRESH * lw:
                    continue
                inter = len(wset & kw)
                if inter >= SAME_THRESH * (lw + lk - inter):
                    dup = True
                    break
            if not dup:
                kept.append((piece, masked, wset))
        kept_all[tok] = kept
    return kept_all


def conflicts(row, taken):
    piece, _, wset = row
    lw = len(wset)
    for tp, _, tw in taken:
        if piece == tp:
            return True
        lt = len(tw)
        if lw < SAME_THRESH * lt or lt < SAME_THRESH * lw:
            continue
        inter = len(wset & tw)
        if inter >= SAME_THRESH * (lw + lt - inter):
            return True
    return False


def generate_questions(rng, occ, size, n=600, dedup=True):
    pool = sorted(tok for tok, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    qs, ans, targets = [], [], []
    while len(qs) < n:
        batch = rng.sample(pool, len(pool))[: n - len(qs)]
        for ch in batch:
            own = rng.sample(occ[ch], 2 * size)
            groups = [own[size:]]
            taken = list(own)
            for other in rng.sample(pool, len(pool)):
                if len(groups) == 5:
                    break
                if other == ch:
                    continue
                cand = occ[other]
                got = []
                for row in rng.sample(cand, len(cand)):
                    if not dedup or not conflicts(row, taken + got):
                        got.append(row)
                        if len(got) == size:
                            break
                if len(got) == size:
                    groups.append(got)
                    taken.extend(got)
            if len(groups) < 5:
                raise RuntimeError("Insufficient distinct inscriptions")
            order = rng.sample(range(5), 5)
            fmt = lambda rows: [(r[1], r[1].index(MASK)) for r in rows]
            qs.append({"given": fmt(own[:size]), "choices": [fmt(groups[k]) for k in order]})
            ans.append(order.index(0))
            targets.append(ch)
    return qs, ans, targets, len(pool)


def feat_ctx(group):
    f = Counter()
    for line, pos in group:
        ln = len(line)
        for d, wt in ((-2, 0.5), (-1, 1.0), (1, 1.0), (2, 0.5)):
            j = pos + d
            tok = line[j] if 0 <= j < ln else ("^" if j < 0 else "$")
            if tok != "□":
                f[(d, tok)] += wt
    return f


def feat_whole(group):
    f = {}
    for line, _ in group:
        for tok in set(line) - {"□", MASK}:
            f[tok] = f.get(tok, 0) + 1
    return f


def score_cosine(bags):
    n = len(bags)
    df = Counter()
    for b in bags:
        for k in b:
            df[k] += 1
    idf = {k: math.log(1.0 + n / v) for k, v in df.items()}
    vecs = []
    norms = []
    for b in bags:
        v = {k: math.sqrt(val) * idf[k] for k, val in b.items()}
        vecs.append(v)
        norms.append(math.sqrt(sum(x * x for x in v.values())))
    v0, n0 = vecs[0], norms[0]
    out = []
    for v, nv in zip(vecs[1:], norms[1:]):
        if not n0 or not nv:
            out.append(0.0)
        else:
            dot = sum(x * v[k] for k, x in v0.items() if k in v)
            out.append(dot / (n0 * nv))
    return out


def first_argmax(scores):
    return scores.index(max(scores))


def eval_questions(qs, ans, targets=None, rng_ctl=None, only_combined=False):
    ctx_ok = whole_ok = comb_ok = rand_ok = neg_ok = neg_n = 0
    for idx, (q, a) in enumerate(zip(qs, ans)):
        groups = [q["given"], *q["choices"]]
        sc = score_cosine([feat_ctx(g) for g in groups])
        sw = score_cosine([feat_whole(g) for g in groups])
        sb = [x + y for x, y in zip(sc, sw)]
        comb_ok += first_argmax(sb) == a
        if not only_combined:
            ctx_ok += first_argmax(sc) == a
            whole_ok += first_argmax(sw) == a
            if rng_ctl is not None:
                rand_ok += rng_ctl.randrange(5) == a
                j = rng_ctl.randrange(len(qs))
                if targets[j] != targets[idx]:
                    neg_groups = [qs[j]["given"], *q["choices"]]
                    nsc = score_cosine([feat_ctx(g) for g in neg_groups])
                    nsw = score_cosine([feat_whole(g) for g in neg_groups])
                    neg_ok += first_argmax([x + y for x, y in zip(nsc, nsw)]) == a
                    neg_n += 1
    return {
        "ctx": ctx_ok,
        "whole": whole_ok,
        "both": comb_ok,
        "rand": rand_ok,
        "neg": neg_ok,
        "neg_n": neg_n,
    }


def main():
    t0 = time.time()
    mode = sys.argv[1]
    corpus = load_corpus()

    if mode == "counts":
        cnt = Counter(tok for _, lines in corpus for line in lines for tok in line if tok != "□")
        for dec in (True, False):
            vals = [v for t, v in cnt.items() if is_kind(t, dec)]
            bins = Counter("1" if v == 1 else "2" if v == 2 else "3-15" if v < 16 else "16+" for v in vals)
            print("dec" if dec else "und", "total=", len(vals), dict(sorted(bins.items())))
            occ = build_usages(corpus, dec, dedup=True)
            pools = {s: sum(2 * s <= len(r) < 4 * s for r in occ.values()) for s in SIZES}
            print("  dedup pools:", pools)
        lo, hi = wilson_ci(1055, 1200, 10)
        print(f"Wilson 95% CI for 1055/1200 (m=10): [{lo:.4f}, {hi:.4f}]")
        lo2, hi2 = wilson_ci(1055, 1200, 1200)
        print(f"Wilson 95% CI for 1055/1200 (m=1200): [{lo2:.4f}, {hi2:.4f}]")

    elif mode == "sets12":
        for dec in (True, False):
            occ = build_usages(corpus, dec, dedup=True)
            for size in SIZES:
                tot = Counter()
                per_set = []
                for s in (1, 2):
                    rng = random.Random(f"{s}-{size}-{dec}")
                    qs, ans, targets, n_pool = generate_questions(rng, occ, size, 600, dedup=True)
                    r = eval_questions(qs, ans)
                    per_set.append((s, r["ctx"], r["whole"], r["both"]))
                    tot["ctx"] += r["ctx"]
                    tot["whole"] += r["whole"]
                    tot["both"] += r["both"]
                tag = f"{'dec' if dec else 'und'}-{size}"
                print(f"{tag:6s} pool={n_pool:3d} sets={per_set} sum_ctx={tot['ctx']} sum_whole={tot['whole']} sum_both={tot['both']} ({tot['both']/1200:.1%})")

    elif mode == "seeds310":
        for dec in (True, False):
            occ = build_usages(corpus, dec, dedup=True)
            for size in (1, 4, 8):
                vals = []
                for k in range(3, 11):
                    rng = random.Random(f"{k}-{size}-{dec}")
                    qs, ans, _, _ = generate_questions(rng, occ, size, 600, dedup=True)
                    r = eval_questions(qs, ans, only_combined=True)
                    vals.append(r["both"])
                tag = f"{'dec' if dec else 'und'}-{size}"
                print(f"{tag:6s} seeds3-10={vals} mean={sum(vals)/(8*600):.3%}")

    elif mode == "fresh":
        s_start = int(sys.argv[2])
        s_end = int(sys.argv[3])
        seeds = [f"w5-{i}" for i in range(s_start, s_end + 1)]
        for dec in (True, False):
            occ = build_usages(corpus, dec, dedup=True)
            for size in SIZES:
                for sd in seeds:
                    rng = random.Random(f"indep-{sd}-{size}-{dec}")
                    qs, ans, targets, n_pool = generate_questions(rng, occ, size, 600, dedup=True)
                    ctl = random.Random(f"ctl-{sd}-{size}-{dec}")
                    r = eval_questions(qs, ans, targets=targets, rng_ctl=ctl)
                    tag = f"{'dec' if dec else 'und'}-{size}"
                    print(f"{sd} {tag:6s} pool={n_pool:3d} ctx={r['ctx']} whole={r['whole']} both={r['both']} rand={r['rand']} neg={r['neg']}/{r['neg_n']}")

    elif mode == "nodedup":
        for dec in (True, False):
            occ = build_usages(corpus, dec, dedup=False)
            for size in SIZES:
                sd = "w5-1"
                rng = random.Random(f"indep-{sd}-{size}-{dec}-nd")
                qs, ans, targets, n_pool = generate_questions(rng, occ, size, 600, dedup=False)
                ctl = random.Random(f"ctl-{sd}-{size}-{dec}-nd")
                r = eval_questions(qs, ans, targets=targets, rng_ctl=ctl)
                tag = f"{'dec' if dec else 'und'}-{size}"
                print(f"nodedup {sd} {tag:6s} pool={n_pool:3d} ctx={r['ctx']} whole={r['whole']} both={r['both']} rand={r['rand']} neg={r['neg']}/{r['neg_n']}")

    print(f"elapsed={time.time()-t0:.2f}s")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
