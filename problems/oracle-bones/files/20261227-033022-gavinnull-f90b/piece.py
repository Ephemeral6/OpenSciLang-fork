#!/usr/bin/env python3
"""同片语境：用例所在片上其他卜辞的用字，能否在“用法 + 著录层”之外帮助认出同一个字。判据见 criteria.md。

在仓库根目录运行，只用 Python 标准库，单线程：
  python3 piece.py out.json [1|1,2] 出题（调用 reliability.py）、在第 1 组上选权重与 μ、对照、整群区间、分层
  python3 piece.py                 供 reliability.py 调用的方法程序：从标准输入读题，输出答案
                                   （python3 problems/oracle-bones/tools/reliability.py piece.py [--set 2]）
方法程序拿不到片号，只能按卜辞原文在 corpus.json 中查回片号和被隐去的字（locate）；隐去的字不能确定时，全部候选字都从同片语境中删去。
"""
import json, math, os, random, subprocess, sys
from collections import Counter
from pathlib import Path

if os.environ.get("PYTHONHASHSEED") != "0":  # 整条用字来自集合，固定哈希种子以便逐数重现
    sys.exit(subprocess.run([sys.executable, *sys.argv], env={**os.environ, "PYTHONHASHSEED": "0"}).returncode)

sys.path.insert(0, str(Path("problems/oracle-bones/tools").resolve()))
import reliability as R
from usage import corpus

GRID = (0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0)
LAM, BOOT, EPS, BSEEDS = 0.5, 2000, 1e-9, 5
# 供方法程序使用：第 1 组上选出的是 global、μ = 0（即 2999 的组合本身）。
# 环境变量 PIECE_WEIGHT、PIECE_MU 可改用其他值，例如第 1 组上最好的非零值 global、0.05（out.json 的 choice.CK_nonzero_posthoc）
CHOSEN_WEIGHT = os.environ.get("PIECE_WEIGHT", "global")
CHOSEN_MU = float(os.environ.get("PIECE_MU", "0"))


def st(p):
    if p.startswith("HD"):
        return "HD"
    n = int(p[1:])
    for hi, s in ((19753, "P1"), (22536, "P1附"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return s
    return "摹本"


class Pieces:
    def __init__(self, data):
        self.lines = {p: ls for p, ls in data}
        self.label = {p: st(p) for p in self.lines}
        df = Counter(t for ls in self.lines.values() for t in {t for l in ls for t in l} - {"□"})
        n = len(self.lines)
        self.idf = {t: math.log(1 + n / v) for t, v in df.items()}
        self.maps = {}

    def line_index(self, piece, hidden, ch):
        for j, l in enumerate(self.lines[piece]):
            if len(l) == len(hidden) and all((c == "◎") if c2 == ch else c == c2 for c, c2 in zip(hidden, l)):
                return j
        raise ValueError((piece, ch))

    def context(self, piece, j, own, mask, mapping=None):
        """片上除第 j 条以外、不含本组目标字的各条卜辞的用字（每条按集合），删去 □ 和本题的字。
        mapping 为对照用的片对照表：换成另一片（同条数），仍跳过第 j 条。"""
        src = mapping[piece] if mapping else piece
        out = Counter()
        for k, l in enumerate(self.lines[src]):
            if k != j and own not in l:
                out.update(set(l) - {"□"} - mask)
        return out

    def mapping(self, key, seed):
        """把每片换成同组（key 相同）中随机的另一片；组内只有一片时不变。"""
        groups = {}
        for p in sorted(self.lines):
            groups.setdefault(key(p), []).append(p)
        rng, out = random.Random(seed), {}
        for ps in groups.values():
            perm = ps[:]
            rng.shuffle(perm)
            out.update(zip(ps, perm))
        return out


def cos_idf(a, b, idf):
    va = {k: math.sqrt(v) * idf.get(k, 1) for k, v in a.items()}
    vb = {k: math.sqrt(v) * idf.get(k, 1) for k, v in b.items()}
    dot = sum(v * vb[k] for k, v in va.items() if k in vb)
    na = math.sqrt(sum(v * v for v in va.values()))
    nb = math.sqrt(sum(v * v for v in vb.values()))
    return dot / (na * nb) if na and nb else 0.0


def k_scores(bags, weight, P):
    if weight == "local":
        w = R.weights(bags)
        return [R.similarity(bags[0], b, w) for b in bags[1:]]
    return [cos_idf(bags[0], b, P.idf) for b in bags[1:]]


def u_scores(q):
    return [a + b for a, b in zip(R.scores(q, R.neighbours), R.scores(q, R.whole))]


def s_scores(pieces_by_group, P):
    """2999 的著录层余弦（原始计数，不开方）。"""
    vec = [Counter(P.label[p] for p in g) for g in pieces_by_group]
    cos = lambda a, b: sum(a[k] * b[k] for k in a) / math.sqrt(sum(v * v for v in a.values()) * sum(v * v for v in b.values()))
    return [cos(vec[0], v) for v in vec[1:]]


def credit(s, k):
    m = max(s)
    top = [i for i, x in enumerate(s) if x >= m - EPS]
    return 1 / len(top) if k in top else 0.0


def add(*xs):
    return [sum(t) for t in zip(*xs)]


def scale(x, c):
    return [c * v for v in x]


# ---------- 方法程序（供 reliability.py 调用） ----------
def line_index(P):
    """隐去某字后的卜辞 -> [(片号, 第几条, 隐去的字)]。"""
    index = {}
    for p, ls in P.lines.items():
        for j, l in enumerate(ls):
            for ch in dict.fromkeys(l):
                if ch != "□":
                    index.setdefault(tuple("◎" if c == ch else c for c in l), []).append((p, j, ch))
    return index


def locate(q, index):
    """按卜辞原文查回每条用例的 (片号, 第几条, 隐去的字)，并返回要从同片语境中删去的字和各组的候选字。"""
    hits = [[index.get(tuple(line), []) for line, _ in g] for g in [q["given"]] + q["choices"]]
    # 同一组各条隐去的是同一个字，同一题五组同属已释读或未释读：只留符合这两点的候选字
    cand = [set.intersection(*({h[2] for h in hs} for hs in g if hs)) if any(g) else set() for g in hits]
    kinds = [k for k in (lambda c: len(c) == 1, lambda c: c.startswith("[")) if all(any(map(k, c)) for c in cand if c)]
    cand = [{c for c in cs if any(k(c) for k in kinds)} for cs in cand]
    # 每组只取一个字（第一条有结果的卜辞在语料中第一个符合的候选字），各条都按这个字查回；同文多片时取语料中的第一处
    pick = [next((h[2] for hs in g for h in hs if h[2] in cs), None) for g, cs in zip(hits, cand)]
    found = [[next((h for h in hs if h[2] == c), None) for hs in g] for g, c in zip(hits, pick)]
    # 隐去的字无法确定时，把全部候选字都从同片语境中删去，以免泄露答案
    return found, set().union(*cand), cand, hits


def answer_stdin():
    qs = json.load(sys.stdin)
    P = Pieces(corpus())
    index = line_index(P)
    out, amb, miss, multi, masked = [], 0, 0, 0, 0
    for q in qs:
        found, mask, cand, hits = locate(q, index)
        amb += sum(len({h[0] for h in hs}) > 1 for g in hits for hs in g)
        miss += sum(not hs for g in hits for hs in g)
        multi += sum(len(cs) > 1 for cs in cand)
        masked += len(mask)
        bags = []
        for row in found:
            b = Counter()
            for h in row:
                if h:
                    b.update(P.context(h[0], h[1], h[2], mask))
            bags.append(b)
        u = u_scores(q)
        s = s_scores([[h[0] for h in row if h] for row in found], P) if all(all(row) for row in found) else [0.0] * 5
        k = k_scores(bags, CHOSEN_WEIGHT, P)
        c = add(u, scale(s, LAM), scale(k, CHOSEN_MU))
        out.append(c.index(max(c)))
    print(f"lines matched to several pieces: {amb}, unmatched: {miss}, groups with several candidate characters: {multi}, "
          f"masked characters per question: {masked / len(qs):.2f}", file=sys.stderr)
    json.dump(out, sys.stdout)


# ---------- 分析 ----------
def boot(rows, value, seed):
    by = {}
    for r in rows:
        by.setdefault(r["target"], []).append(value(r))
    cl = [(sum(v), len(v)) for v in by.values()]
    rng, k, out = random.Random(seed), len(cl), []
    for _ in range(BOOT):
        draw = [cl[rng.randrange(k)] for _ in range(k)]
        out.append(100 * sum(s for s, _ in draw) / sum(n for _, n in draw))
    out.sort()
    return [round(out[int(0.025 * BOOT)], 2), round(out[int(0.975 * BOOT) - 1], 2)]


def analyse(path, sets):
    P = Pieces(corpus())
    mapA = P.mapping(lambda p: len(P.lines[p]), "A")
    mapB = [P.mapping(lambda p: (P.label[p], len(P.lines[p])), f"B{i}") for i in range(BSEEDS)]
    multi = [p for p in P.lines if len(P.lines[p]) > 1]
    fixed = {"A": sum(mapA[p] == p for p in multi), "B": [sum(m[p] == p for p in multi) for m in mapB], "multi_line_pieces": len(multi)}
    rows, positive = [], {}
    for dec in (True, False):
        occ = R.examples(dec)
        info = {id(r[1]): (r[0], c) for c, rows_ in occ.items() for r in rows_}
        for number in sets:
            for size in R.SIZES:
                qs, ans, nchars = R.make(random.Random(f"{number}-{size}-{dec}"), occ, size)
                first = 0
                for q, a in zip(qs, ans):
                    groups = [q["given"]] + q["choices"]
                    ex = [[info[id(l)] + (l,) for l, _ in g] for g in groups]  # (片号, 字, 卜辞)
                    own = [g[0][1] for g in ex]
                    mask = set(own)
                    jx = [[P.line_index(p, l, c) for p, c, l in g] for g in ex]
                    u = u_scores(q)
                    first += u.index(max(u)) == a
                    s = s_scores([[p for p, _, _ in g] for g in ex], P)

                    def bags(mapping):
                        return [sum((P.context(p, j, c, mask, mapping) for (p, c, _), j in zip(g, js)), Counter()) for g, js in zip(ex, jx)]

                    real = bags(None)
                    ks = {}
                    for w in ("local", "global"):
                        ks[w] = k_scores(real, w, P)
                        ks[w + "_A"] = k_scores(bags(mapA), w, P)
                        for i, m in enumerate(mapB):
                            ks[f"{w}_B{i}"] = k_scores(bags(m), w, P)
                    # 同文：题干片的其他卜辞与正确组片的其他卜辞有一对用字大多相同
                    def others(g, js):
                        return [set(l) - {"□", "◎"} - mask for (p, c, _), j in zip(g, js) for k, l in enumerate(P.lines[p]) if k != j and c not in l]
                    so, co = others(ex[0], jx[0]), others(ex[a + 1], jx[a + 1])
                    tongwen = any(x and y and R.alike(x, y) for x in so for y in co)
                    # 看过结果后加：两条都至少有 4 个不同的字才算同文（排除“一”“二告”之类的兆序、兆辞短行）
                    tongwen4 = any(len(x) >= 4 and len(y) >= 4 and R.alike(x, y) for x in so for y in co)
                    # 看过结果后加：题干每条用例两侧紧邻都是 □（305a 的 I1 = 0；行首、行尾算可辨认）
                    broken = all(all(0 <= i + d < len(l) and l[i + d] == "□" for d in (-1, 1)) for l, i in q["given"])
                    rows.append({"set": number, "dec": dec, "size": size, "target": own[0], "answer": a, "u": u, "s": s, "k": ks,
                                 "stem_empty": not real[0], "corr_empty": not real[a + 1], "tongwen": tongwen, "tongwen4": tongwen4, "broken": broken,
                                 "same_stratum": bool({P.label[p] for p, _, _ in ex[0]} & {P.label[p] for p, _, _ in ex[a + 1]})})
                positive[f"{number}-{size}-{dec}"] = first
                print(f"set {number} dec={dec} size={size} chars={nchars} first-max={first}", file=sys.stderr, flush=True)

    def sc(r, method, w="global", mu=0.0, kkey=""):
        u, s = r["u"], r["s"]
        k = r["k"][w + kkey] if mu else [0.0] * 5
        if method == "U":
            v = u
        elif method == "S":
            v = s
        elif method == "K":
            v = r["k"][w + kkey]
        elif method == "C":
            v = add(u, scale(s, LAM))
        elif method == "UK":
            v = add(u, scale(k, mu))
        else:  # CK
            v = add(u, scale(s, LAM), scale(k, mu))
        return credit(v, r["answer"])

    set1 = [r for r in rows if r["set"] == 1]
    grid = {m: {w: {str(mu): round(sum(sc(r, m, w, mu) for r in set1), 2) for mu in GRID} for w in ("local", "global")} for m in ("UK", "CK")}
    choice = {}
    for m in ("UK", "CK"):
        best = max(((w, mu) for w in ("local", "global") for mu in GRID), key=lambda t: (grid[m][t[0]][str(t[1])], -t[1], t[0] == "global"))
        choice[m] = {"weight": best[0], "mu": best[1]}
    wC, muC = choice["CK"]["weight"], choice["CK"]["mu"]
    # 看过第 1 组结果后加的敏感性分析：第 1 组上最好的非零 μ（仍只用第 1 组选）
    wN, muN = max(((w, mu) for w in ("local", "global") for mu in GRID if mu), key=lambda t: (grid["CK"][t[0]][str(t[1])], -t[1], t[0] == "global"))
    choice["CK_nonzero_posthoc"] = {"weight": wN, "mu": muN}
    wU, muU = choice["UK"]["weight"], choice["UK"]["mu"]

    def summary(g, key):
        t = lambda f: round(sum(f(r) for r in g), 2)
        out = {"n": len(g), "chars": len({r["target"] for r in g}),
               "U": t(lambda r: sc(r, "U")), "S": t(lambda r: sc(r, "S")), "C": t(lambda r: sc(r, "C")),
               "K": t(lambda r: sc(r, "K", wC)), "K_A": t(lambda r: sc(r, "K", wC, kkey="_A")),
               "UK": t(lambda r: sc(r, "UK", wU, muU)), "CK": t(lambda r: sc(r, "CK", wC, muC)),
               "K_B": [t(lambda r, i=i: sc(r, "K", wC, kkey=f"_B{i}")) for i in range(BSEEDS)],
               "CKnz": t(lambda r: sc(r, "CK", wN, muN)),
               "CKnz_A": t(lambda r: sc(r, "CK", wN, muN, "_A")),
               "CKnz_B": [t(lambda r, i=i: sc(r, "CK", wN, muN, f"_B{i}")) for i in range(BSEEDS)],
               "stem_empty": sum(r["stem_empty"] for r in g), "tongwen": sum(r["tongwen"] for r in g), "tongwen4": sum(r["tongwen4"] for r in g)}
        if g:
            ckb = lambda r: sum(sc(r, "CK", wN, muN, f"_B{i}") for i in range(BSEEDS)) / BSEEDS
            kb = lambda r: sum(sc(r, "K", wC, kkey=f"_B{i}") for i in range(BSEEDS)) / BSEEDS
            out["CK_minus_C_ci"] = boot(g, lambda r: sc(r, "CK", wC, muC) - sc(r, "C"), "ckc" + key)
            out["UK_minus_U_ci"] = boot(g, lambda r: sc(r, "UK", wU, muU) - sc(r, "U"), "uku" + key)
            out["K_minus_KA_ci"] = boot(g, lambda r: sc(r, "K", wC) - sc(r, "K", wC, kkey="_A"), "kka" + key)
            out["K_minus_KB_ci"] = boot(g, lambda r: sc(r, "K", wC) - kb(r), "kkb" + key)
            out["CKnz_minus_C_ci"] = boot(g, lambda r: sc(r, "CK", wN, muN) - sc(r, "C"), "cnc" + key)
            out["CKnz_minus_CKnzB_ci"] = boot(g, lambda r: sc(r, "CK", wN, muN) - ckb(r), "cnb" + key)
        return out

    report = {"positive_control_first_max": positive, "map_fixed_points": fixed, "grid_set1": grid, "choice": choice,
              "cells": [], "pooled": []}
    # 只出现一次的未释读字（usage.py 的计数方式）：所在片上是否还有其他可辨认的卜辞
    occ1 = Counter(t for ls in P.lines.values() for l in ls for t in l if t.startswith("["))
    single = {t for t, v in occ1.items() if v == 1}
    sizes = Counter()
    for p, ls in P.lines.items():
        for j, l in enumerate(ls):
            for t in set(l) & single:
                sizes[sum(P.context(p, j, t, {t}).values()) and min(3, len(P.context(p, j, t, {t})) // 5 + 1)] += 1
    report["singletons"] = {"n": len(single), "context_tokens_bucket": {str(k): v for k, v in sorted(sizes.items())},
                            "note": "0 = 同片没有其他可辨认的字；1 = 1-4 个不同字；2 = 5-9；3 = 10 个以上"}
    for number in sets:
        for dec in (True, False):
            for size in R.SIZES:
                g = [r for r in rows if r["set"] == number and r["dec"] == dec and r["size"] == size]
                report["cells"].append({"set": number, "dec": dec, "size": size, **{k: v for k, v in summary(g, f"{number}{dec}{size}").items() if not k.endswith("_ci")}})
    for dec in (True, False):
        for size in R.SIZES:
            key = f"{dec}{size}"
            g = [r for r in rows if r["dec"] == dec and r["size"] == size]
            cell = {"dec": dec, "size": size, **summary(g, key)}
            if True:
                for name, part in (("by_stem_nonempty", [r for r in g if not r["stem_empty"]]), ("by_stem_empty", [r for r in g if r["stem_empty"]]),
                                   ("by_tongwen", [r for r in g if r["tongwen"]]), ("by_not_tongwen_nonempty", [r for r in g if not r["tongwen"] and not r["stem_empty"]]),
                                   ("by_broken", [r for r in g if r["broken"]]), ("by_broken_nonempty", [r for r in g if r["broken"] and not r["stem_empty"]]),
                                   ("by_tongwen4", [r for r in g if r["tongwen4"]]), ("by_not_tongwen4_nonempty", [r for r in g if not r["tongwen4"] and not r["stem_empty"]]),
                                   ("by_same_stratum", [r for r in g if r["same_stratum"]]), ("by_cross_stratum", [r for r in g if not r["same_stratum"]])):
                    cell[name] = summary(part, key + name)
            report["pooled"].append(cell)
    for number in sets:
        g = [r for r in rows if r["set"] == number]
        report[f"set{number}_all"] = {k: v for k, v in summary(g, f"all{number}").items() if not k.endswith("_ci")}
    with open(path, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=1)
    print(json.dumps({"choice": choice, **{f"set{n}": report[f"set{n}_all"] for n in sets}}, ensure_ascii=False))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8")
    if len(sys.argv) > 1:
        analyse(sys.argv[1], [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [1, 2])
    else:
        answer_stdin()
