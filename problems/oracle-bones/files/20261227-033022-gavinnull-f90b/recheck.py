#!/usr/bin/env python3
"""评审后补充的复核，出题与 piece.py 相同（两组共 16 格，每格 600 题）：
1. 方法程序按卜辞原文查回隐去的字：改正前（每组取第一条的第一处）与改正后（piece.locate）各有多少题与真实的 5 个字不同，真实字是否都被删去；
   并逐条核对每一条用例查回的字（任何一条不对即算该题不对）。
2. 对照 A 换成 100 种随机映射（种子 A0 至 A99），报告 K 与对照的差，对照的取值范围，以及 K 与随机水平 20% 的差；
   未释读、每组 1 条另报跨层和题干有同片语境两个分层。区间为按目标字整群重抽 2000 次的 95% 区间。
在仓库根目录运行：python3 recheck.py out.json（16 个进程，每格一个）
"""
import json, random, sys
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from piece import R, Pieces, corpus, k_scores, credit, boot, line_index, locate

NA = 100


def cell(arg):
    dec, number, size = arg
    P = Pieces(corpus())
    index = line_index(P)
    key = lambda p: len(P.lines[p])
    mapA, maps = P.mapping(key, "A"), [P.mapping(key, f"A{i}") for i in range(NA)]
    occ = R.examples(dec)
    info = {id(r[1]): (r[0], c) for c, rs in occ.items() for r in rs}
    qs, ans, _ = R.make(random.Random(f"{number}-{size}-{dec}"), occ, size)
    st, rows = Counter(), []
    for q, a in zip(qs, ans):
        groups = [q["given"]] + q["choices"]
        ex = [[info[id(l)] + (l,) for l, _ in g] for g in groups]  # (片号, 字, 卜辞)
        own = [g[0][1] for g in ex]
        mask = set(own)
        found, rmask, cand, hits = locate(q, index)
        old = {next((hs[0][2] for hs in g if hs), None) for g in hits}  # 改正前删去的字：每组第一条的第一处
        st["old_differs"] += old != mask
        st["old_misses_true"] += bool(mask - old)
        # 逐条核对：任何一条查回的字与本组真实的字不同（或查不到）即算不对
        st["old_differs_any_line"] += any(not hs or hs[0][2] != o for g, o in zip(hits, own) for hs in g)
        st["new_differs"] += any(h is None or h[2] != o for row, o in zip(found, own) for h in row)
        # 第一轮改正的查回（各条分别取第一处属于候选字的），第二轮评审指出同组各条可能取到不同的字
        prev = [[next((h for h in hs if h[2] in cs), None) for hs in g] for g, cs in zip(hits, cand)]
        st["prev_differs"] += any(h is None or h[2] != o for row, o in zip(prev, own) for h in row)
        st["new_inconsistent_groups"] += sum(len({h[2] for h in row if h}) > 1 for row in found)
        st["new_misses_true"] += bool(mask - rmask)
        st["new_extra_masked"] += len(rmask - mask)
        st["new_several_candidates"] += any(len(c) > 1 for c in cand)
        jx = [[P.line_index(p, l, c) for p, c, l in g] for g in ex]

        def bags(m):
            return [sum((P.context(p, j, c, mask, m) for (p, c, _), j in zip(g, js)), Counter()) for g, js in zip(ex, jx)]

        real = bags(None)
        rows.append({"dec": dec, "size": size, "target": own[0], "stem_nonempty": bool(real[0]),
                     "cross": not ({P.label[p] for p, _, _ in ex[0]} & {P.label[p] for p, _, _ in ex[a + 1]}),
                     "k": credit(k_scores(real, "global", P), a), "kA": credit(k_scores(bags(mapA), "global", P), a),
                     "kAs": [credit(k_scores(bags(m), "global", P), a) for m in maps]})
    print(f"set {number} dec={dec} size={size} {dict(st)}", file=sys.stderr, flush=True)
    return {"set": number, "dec": dec, "size": size, **st}, rows


def summary(g, key):
    n = len(g)
    seeds = [100 * sum(r["kAs"][i] for r in g) / n for i in range(NA)]
    mean = lambda r: sum(r["kAs"]) / NA
    return {"n": n, "chars": len({r["target"] for r in g}), "K": round(100 * sum(r["k"] for r in g) / n, 2),
            "A_seed_A": round(100 * sum(r["kA"] for r in g) / n, 2),
            "A100_mean": round(sum(seeds) / NA, 2), "A100_min": round(min(seeds), 2), "A100_max": round(max(seeds), 2),
            "K_minus_A_seedA_ci": boot(g, lambda r: r["k"] - r["kA"], "kka" + key),
            "K_minus_A100mean_ci": boot(g, lambda r: r["k"] - mean(r), "kam" + key),
            "K_minus_chance_ci": boot(g, lambda r: r["k"] - 0.2, "kch" + key)}


def main(path):
    jobs = [(dec, number, size) for dec in (True, False) for number in (1, 2) for size in R.SIZES]
    with Pool(16) as pool:
        res = pool.map(cell, jobs)
    rows = [r for _, rs in res for r in rs]
    out = {"reconstruction": [s for s, _ in res], "pooled": []}
    for dec in (True, False):
        for size in R.SIZES:
            g = [r for r in rows if r["dec"] == dec and r["size"] == size]
            c = {"dec": dec, "size": size, **summary(g, f"{dec}{size}")}
            if not dec and size == 1:
                c["by_cross_stratum"] = summary([r for r in g if r["cross"]], f"{dec}{size}cross")
                c["by_stem_nonempty"] = summary([r for r in g if r["stem_nonempty"]], f"{dec}{size}nonempty")
            out["pooled"].append(c)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
