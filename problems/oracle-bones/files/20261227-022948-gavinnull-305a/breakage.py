"""残缺程度与 reliability.py 内置方法的正确率。判据见 criteria.md。
在仓库根目录运行：python3 breakage.py 输出.json
出题与用法评分直接调用 problems/oracle-bones/tools/reliability.py；著录层划分与 2999/24dc 相同。只用 Python 标准库。
"""
import sys, json, math, random
from collections import Counter

sys.path.insert(0, "problems/oracle-bones/tools")
import reliability as R
from usage import corpus, occurrences

EPS = 1e-9
LAM = 0.5  # 2999 在第 1 组上选出的 λ
BOOT = 2000


def st(p):
    if p.startswith("HD"):
        return "HD"
    n = int(p[1:])
    for hi, s in ((19753, "P1"), (22536, "P1附"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return s
    raise ValueError(p)


def legible(line, j):
    return not (0 <= j < len(line)) or line[j] != "□"


def i1(line, i):
    return sum(legible(line, i + d) for d in (-1, 1))


def l2(line, i):
    return sum(legible(line, i + d) for d in (-2, -1, 1, 2))


def wcount(line):
    return len(R.words(line))


def credit(s, k):
    m = max(s)
    top = [i for i, x in enumerate(s) if x >= m - EPS]
    return 1 / len(top) if k in top else 0.0


def u_scores(q):
    return [a + b for a, b in zip(R.scores(q, R.neighbours), R.scores(q, R.whole))]


def cos(a, b):
    dot = sum(v * b.get(k, 0) for k, v in a.items())
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return dot / (na * nb) if na and nb else 0.0


def blank(given, offsets):
    """把题干中各条卜辞指定偏移处原本可辨认的字改成 □（行首、行尾不变）。offsets=None 表示除 ◎ 外全部。"""
    out = []
    for line, i in given:
        new = list(line)
        for j in range(len(new)):
            if j != i and (offsets is None or j - i in offsets):
                new[j] = "□"
        out.append([new, i])
    return out


def questions():
    out = {}
    lab = {p: st(p) for p, _ in corpus()}
    for dec in (True, False):
        occ = R.examples(dec)
        piece_of = {id(r[1]): r[0] for rows in occ.values() for r in rows}
        char_of = {id(r[1]): c for c, rows in occ.items() for r in rows}
        for size in (1, 2):
            for number in (1, 2):
                qs, ans, nchars = R.make(random.Random(f"{number}-{size}-{dec}"), occ, size)
                recs = []
                for q, a in zip(qs, ans):
                    u = u_scores(q)
                    groups = [q["given"]] + q["choices"]
                    sv = [Counter(lab[piece_of[id(l)]] for l, _ in g) for g in groups]
                    s = [cos(sv[0], v) for v in sv[1:]]
                    c = [x + LAM * y for x, y in zip(u, s)]
                    g = q["given"]
                    corr = q["choices"][a]
                    rec = {
                        "char": char_of[id(g[0][0])],
                        "first": int(u.index(max(u)) == a),
                        "U": credit(u, a), "S": credit(s, a), "C": credit(c, a),
                        "I1": sum(i1(l, i) for l, i in g), "L": sum(l2(l, i) for l, i in g),
                        "W": sum(wcount(l) for l, _ in g),
                        "I1c": sum(i1(l, i) for l, i in corr),
                        "hd": int(any(piece_of[id(l)].startswith("HD") for grp in groups for l, _ in grp)),
                    }
                    for name, offs in (("inj1", (-1, 1)), ("inj2", (-2, -1, 1, 2)), ("injall", None)):
                        q2 = {"given": blank(g, offs), "choices": q["choices"]}
                        rec[name] = credit(u_scores(q2), a)
                    # 事后补充的计分对照：题干换成两侧各两个 □ 的空卜辞，没有任何特征（含行首、行尾），应恰为 20%
                    q0 = {"given": [[["□", "□", "◎", "□", "□"], 2] for _ in g], "choices": q["choices"]}
                    rec["injzero"] = credit(u_scores(q0), a)
                    recs.append(rec)
                out[(number, dec, size)] = (recs, nchars)
    return out


def boot_diff(recs, ka, kb, key="U", seed=7):
    """两层正确率之差（层 a − 层 b，百分点），按目标字整群重抽。ka/kb 为判定函数。"""
    by = {}
    for r in recs:
        by.setdefault(r["char"], []).append(r)
    chars = sorted(by)

    def diff(sample):
        a = [r[key] for ch in sample for r in by[ch] if ka(r)]
        b = [r[key] for ch in sample for r in by[ch] if kb(r)]
        if not a or not b:
            return None
        return 100 * (sum(a) / len(a) - sum(b) / len(b))

    point = diff(chars)
    rng = random.Random(seed)
    vals = sorted(v for v in (diff([rng.choice(chars) for _ in chars]) for _ in range(BOOT)) if v is not None)
    return [round(point, 2), round(vals[int(0.025 * len(vals))], 2), round(vals[int(0.975 * len(vals)) - 1], 2)]


def boot_paired(recs, ka, kb, seed=7):
    """同一批题中两种计分之差（ka − kb，百分点），按目标字整群重抽。"""
    by = {}
    for r in recs:
        by.setdefault(r["char"], []).append(r)
    chars = sorted(by)

    def diff(sample):
        rows = [r for ch in sample for r in by[ch]]
        return 100 * sum(r[ka] - r[kb] for r in rows) / len(rows)

    rng = random.Random(seed)
    vals = sorted(diff([rng.choice(chars) for _ in chars]) for _ in range(BOOT))
    return [round(diff(chars), 2), round(vals[int(0.025 * BOOT)], 2), round(vals[int(0.975 * BOOT) - 1], 2)]


def perm_test(recs, top, within, reps=BOOT, seed=11):
    """事后补充：题干 I1 标签置换检验。within=True 时只在同一目标字的题之间置换。
    返回 (观察到的 I1=0 层减 I1=top 层，置换分布的 2.5%、50%、97.5% 分位，置换差不大于观察值的比例)。"""
    def diff(labels):
        a = [r["U"] for r, x in zip(recs, labels) if x == 0]
        b = [r["U"] for r, x in zip(recs, labels) if x == top]
        return 100 * (sum(a) / len(a) - sum(b) / len(b))

    obs_lab = [r["I1"] for r in recs]
    obs = diff(obs_lab)
    groups = {}
    for k, r in enumerate(recs):
        groups.setdefault(r["char"] if within else 0, []).append(k)
    rng = random.Random(seed)
    vals = []
    for _ in range(reps):
        lab = list(obs_lab)
        for idx in groups.values():
            sub = [obs_lab[k] for k in idx]
            rng.shuffle(sub)
            for k, x in zip(idx, sub):
                lab[k] = x
        vals.append(diff(lab))
    vals.sort()
    return {"observed": round(obs, 2), "q025": round(vals[int(0.025 * reps)], 2), "median": round(vals[reps // 2], 2),
            "q975": round(vals[int(0.975 * reps)], 2), "p_le_obs": round(sum(v <= obs + EPS for v in vals) / reps, 4)}


def strata(recs, fn, keys=("U", "C", "S", "inj1", "inj2", "injall", "injzero")):
    out = {}
    for r in recs:
        out.setdefault(fn(r), []).append(r)
    return {str(k): {"n": len(v), "chars": len({r["char"] for r in v}),
                     **{key: round(100 * sum(r[key] for r in v) / len(v), 2) for key in keys}}
            for k, v in sorted(out.items())}


def wband(w, size):
    w = w / size
    return "a<=3" if w <= 3 else ("b4-7" if w <= 7 else "c>=8")


def singletons():
    occ = occurrences(corpus())
    rows = [(c, v[0]) for c, v in occ.items() if c.startswith("[") and len(v) == 1]
    res = {"n": len(rows), "I1": Counter(), "L": Counter(), "W": Counter(), "stratum": Counter(), "I1_by_stratum": {}}
    for c, (p, line, i) in rows:
        a = i1(line, i)
        res["I1"][a] += 1
        res["L"][l2(line, i)] += 1
        res["W"][wband(len(set(line) - {"□", c}), 1)] += 1
        res["stratum"][st(p)] += 1
        res["I1_by_stratum"].setdefault(st(p), Counter())[a] += 1
    return {k: (dict(sorted(v.items())) if isinstance(v, Counter) else
                {s: dict(sorted(x.items())) for s, x in v.items()} if isinstance(v, dict) else v)
            for k, v in res.items()}


def main(path):
    data = questions()
    res = {"positive_control_first_max": {}, "cells": {}, "pooled": {}, "singletons": singletons()}
    for (number, dec, size), (recs, nchars) in data.items():
        name = f"set{number}-{'dec' if dec else 'undec'}-{size}"
        res["positive_control_first_max"][name] = sum(r["first"] for r in recs)
        res["cells"][name] = {"chars": nchars, "by_stem_I1": strata(recs, lambda r: r["I1"])}
    for dec in (True, False):
        for size in (1, 2):
            recs = data[(1, dec, size)][0] + data[(2, dec, size)][0]
            kind = f"{'dec' if dec else 'undec'}-{size}"
            top = 2 * size
            p = {
                "n": len(recs),
                "all": strata(recs, lambda r: "all")["all"],
                "by_stem_I1": strata(recs, lambda r: r["I1"]),
                "by_stem_L": strata(recs, lambda r: r["L"]),
                "by_correct_I1": strata(recs, lambda r: r["I1c"]),
                "by_stem_W": strata(recs, lambda r: wband(r["W"], size)),
                "by_stem_I1_noHD": strata([r for r in recs if not r["hd"]], lambda r: r["I1"]),
                "diff_U_I1_0_minus_top": boot_diff(recs, lambda r: r["I1"] == 0, lambda r: r["I1"] == top),
                "diff_U_I1_low_minus_top": boot_diff(recs, lambda r: r["I1"] < top, lambda r: r["I1"] == top),
                "diff_C_I1_0_minus_top": boot_diff(recs, lambda r: r["I1"] == 0, lambda r: r["I1"] == top, key="C"),
                "inj1_minus_U": boot_paired(recs, "inj1", "U"),
                "inj2_minus_U": boot_paired(recs, "inj2", "U"),
                "injall_minus_U": boot_paired(recs, "injall", "U"),
                "C_minus_U_in_I1_0": boot_paired([r for r in recs if r["I1"] == 0], "C", "U"),
            }
            # 阴性对照：同一格内置换题干的 I1 标签
            rng = random.Random(f"perm-{kind}")
            lab = [r["I1"] for r in recs]
            rng.shuffle(lab)
            shuffled = [dict(r, I1=x) for r, x in zip(recs, lab)]
            p["neg_control_shuffled_I1"] = strata(shuffled, lambda r: r["I1"], keys=("U",))
            p["neg_control_diff"] = boot_diff(shuffled, lambda r: r["I1"] == 0, lambda r: r["I1"] == top)
            # 事后补充：2000 次置换（全体题之间；同一目标字的题之间）
            p["perm_all"] = perm_test(recs, top, within=False)
            p["perm_within_char"] = perm_test(recs, top, within=True)
            p["injzero_minus_U"] = boot_paired(recs, "injzero", "U")
            res["pooled"][kind] = p
    with open(path, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    for k, v in res["positive_control_first_max"].items():
        print(k, v)
    for k, v in res["pooled"].items():
        print(k, "all", v["all"])
        print("  stem I1", v["by_stem_I1"])
        print("  diff U", v["diff_U_I1_0_minus_top"], "C", v["diff_C_I1_0_minus_top"], "neg", v["neg_control_diff"])
    print("singletons", res["singletons"])


if __name__ == "__main__":
    import os
    if os.environ.get("PYTHONHASHSEED") != "0":
        os.environ["PYTHONHASHSEED"] = "0"
        os.execv(sys.executable, [sys.executable] + sys.argv)
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1])
