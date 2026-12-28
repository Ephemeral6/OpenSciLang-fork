#!/usr/bin/env python3
"""Independent recomputation of the combined ("context" + "whole-line words") ranking for 7b9lf.

Usage: python3 indep.py corpus.json
Standard library only. Does not import the topic tools; features/weights/similarity are re-implemented.
"""
import json, math, random, sys
from collections import Counter
from itertools import combinations
from math import comb

TARGET = "[7b9lf]"
data = json.load(open(sys.argv[1], encoding="utf-8"))

occ = {}
for piece, lines in data:
    for line in lines:
        for i, ch in enumerate(line):
            if ch != "□":
                occ.setdefault(ch, []).append((tuple(line), i))


def ctx_vec(contexts):
    f = Counter()
    for line, i in contexts:
        for d, wt in ((-2, .5), (-1, 1), (1, 1), (2, .5)):
            j = i + d
            ch = line[j] if 0 <= j < len(line) else ("^" if j < 0 else "$")
            if ch != "□":
                f[(d, ch)] += wt
    return f


def word_vec(contexts, me, per_line=False, mask_self=True):
    f, seen = Counter(), set()
    for line, i in contexts:
        if mask_self == "pos":  # alternative: drop only the occurrence position itself
            f.update({c for j, c in enumerate(line) if j != i} - {"□"})
            continue
        if per_line:
            if line in seen:
                continue
            seen.add(line)
        drop = {"□", "◎"} | ({me} if mask_self else set())
        f.update(set(line) - drop)
    return f


def idf(vecs):
    df = Counter(k for v in vecs for k in v)
    n = len(vecs)
    return {k: math.log(1 + n / c) for k, c in df.items()}


def cos(a, b, w):
    A = {k: math.sqrt(v) * w.get(k, 1) for k, v in a.items()}
    B = {k: math.sqrt(v) * w.get(k, 1) for k, v in b.items()}
    dot = sum(v * B[k] for k, v in A.items() if k in B)
    na = math.sqrt(sum(v * v for v in A.values()))
    nb = math.sqrt(sum(v * v for v in B.values()))
    return dot / (na * nb) if na and nb else 0.0


cands = sorted(c for c, v in occ.items() if len(v) >= 8 and len(c) == 1)
mine = occ[TARGET]
print("candidates", len(cands), "target uses", len(mine))
co = {ch for line, _ in mine for ch in line} - {"□", TARGET}


def setup(per_line, mask_self):
    C = {c: ctx_vec(occ[c]) for c in cands}
    W = {c: word_vec(occ[c], c, per_line, mask_self) for c in cands}
    return C, W, idf(list(C.values())), idf(list(W.values()))


def ranker(C, W, wc, ww, mode, pool):
    def rank(ctx):
        a, b = ctx_vec(ctx), word_vec(ctx, TARGET)
        out = []
        for c in pool:
            s = 0.0
            if mode in ("ctx", "sum"):
                s += cos(a, C[c], wc)
            if mode in ("words", "sum"):
                s += cos(b, W[c], ww)
            out.append((s, c))
        return sorted(out, reverse=True)
    return rank


def stability(rank, seed, top=10):
    rng, keep = random.Random(seed), Counter()
    for _ in range(20):
        keep.update(c for _, c in rank(rng.sample(mine, len(mine) // 2))[:top])
    return keep


def report(label, per_line, mask_self, mode, pool, seeds=range(50), exact=True):
    C, W, wc, ww = setup(per_line, mask_self)
    rank = ranker(C, W, wc, ww, mode, pool)
    full = rank(mine)[:10]
    keep = stability(rank, 0)
    print(f"\n== {label} (per_line={per_line}, mask_self={mask_self}, mode={mode}, pool={len(pool)})")
    print("seed0:", "  ".join(f"{c} {s:.3f} {keep[c]}/20" for s, c in full))
    top1 = full[0][1]
    dist, anyhit = [], 0
    for sd in seeds:
        k = stability(rank, sd)
        dist.append(k[top1])
        anyhit += any(k[c] >= 15 for _, c in full)
    print(f"{top1} stability over seeds {seeds.start}-{seeds.stop - 1}:", sorted(dist))
    print(f"  seeds with {top1}>=15: {sum(d >= 15 for d in dist)}/{len(dist)}; mean {sum(dist) / len(dist):.2f};" + (f" seed2: {dist[2]};" if len(dist) > 2 else "") + f" seeds where any seed0-top10 char >=15: {anyhit}")
    if exact:
        subs = list(combinations(range(len(mine)), len(mine) // 2))
        hits = Counter()
        for s in subs:
            hits.update(c for _, c in rank([mine[i] for i in s])[:10])
        for _, c in full[:5]:
            p = hits[c] / len(subs)
            tail = sum(comb(20, k) * p ** k * (1 - p) ** (20 - k) for k in range(15, 21))
            print(f"  exact over all {len(subs)} half-subsets: {c} in top10 p={hits[c]}/{len(subs)}={p:.3f}; E[stab]={20 * p:.2f}; P(stab>=15)={tail:.3f}")


report("context only (should equal usage.py near)", False, True, "ctx", cands, exact=False)
report("words only", False, True, "words", cands, seeds=range(1), exact=False)
report("SUM primary", False, True, "sum", cands)
report("SUM per-line word bags", True, True, "sum", cands, exact=False)
report("SUM word bags keep candidate itself", False, False, "sum", cands, exact=False)
report("SUM, co-occurring chars removed from candidates", False, True, "sum", [c for c in cands if c not in co], exact=False)
report("words only, drop-position-only bags", False, "pos", "words", cands, seeds=range(1), exact=False)
report("SUM, drop-position-only bags", False, "pos", "sum", cands)
report("SUM, drop-position-only bags, co-occurring removed", False, "pos", "sum", [c for c in cands if c not in co], exact=False)
print("\nco-occurring candidates removed:", "".join(sorted(c for c in co if c in cands)))
