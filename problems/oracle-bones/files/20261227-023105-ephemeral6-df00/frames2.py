#!/usr/bin/env python3
"""在 e772 的框架上补“比”、两字单位和“亡害/不昷”句式，重算 NAME 比例排名。只用标准库。
用法：python -I frames2.py corpus.json 输出.json
基础框架与 e772 的 frames.py 相同（本文件重新实现，配置 A 用来核对能否重现 e772）。
"""
import json, random, sys
from collections import Counter, defaultdict

FRAMEW = {"令", "乎", "比", "叀", "叶", "以", "率", "弗", "其", "翦", "于", "在", "自"}
STOP = FRAMEW | {"貞", "卜", "□"}
AGT1 = {"叶", "以", "率"}
AGT2 = {"弗其", "弗翦", "其翦"}
PAT2 = {"亡害", "不昷"}
CONTROLS = ["沚", "雀", "畢", "戉", "望", "乘", "臿", "羌", "商", "王", "牛", "雨"]


def g(line, j):
    return line[j] if 0 <= j < len(line) else ""


def unit_frames(line, s, e, cfg):
    """单位为 line[s..e]（含两端）。返回各框架是否满足。"""
    prev, nxt, nxt2 = g(line, s - 1), g(line, e + 1), g(line, e + 1) + g(line, e + 2)
    cmd = prev in ("令", "乎") or (prev == "叀" and nxt == "令")
    agt = nxt in AGT1 or nxt2 in AGT2
    ally = "B" in cfg and prev == "比"
    pat = "D" in cfg and nxt2 in PAT2
    return cmd, agt, ally, pat


def is_name(line, s, e, cfg):
    return any(unit_frames(line, s, e, cfg))


def find_units(corpus, cfg_for_units):
    """两字组合整体处于框架位置的片数，>=2 片的入选。"""
    pieces = defaultdict(set)
    for p, lines in corpus:
        for line in lines:
            for i in range(len(line) - 1):
                a, b = line[i], line[i + 1]
                if a in STOP or b in STOP:
                    continue
                if is_name(line, i, i + 1, cfg_for_units):
                    pieces[(a, b)].add(p)
    return {k for k, v in pieces.items() if len(v) >= 2}, pieces


def occ_name(line, i, cfg, units):
    spans = [(i, i)]
    if "C" in cfg:
        if i + 1 < len(line) and (line[i], line[i + 1]) in units:
            spans.append((i, i + 1))
        if i >= 1 and (line[i - 1], line[i]) in units:
            spans.append((i - 1, i))
    return any(is_name(line, s, e, cfg) for s, e in spans)


def table_for(corpus, occ, cfg, units, minp=20):
    tab = {}
    for c, rows in occ.items():
        ps = {p for p, _, _ in rows}
        if len(ps) < minp:
            continue
        hit = {p for p, line, i in rows if occ_name(line, i, cfg, units)}
        tab[c] = (len(hit), len(ps))
    return tab


def rank(tab, c):
    me = tab[c][0] / tab[c][1]
    return 1 + sum(k / n > me + 1e-12 for k, n in tab.values())


def pseudo(corpus, cfg, units, seed, reps=1000, n=66):
    rng = random.Random(seed)
    by_p = defaultdict(list)
    for p, lines in corpus:
        for line in lines:
            for i, ch in enumerate(line):
                if ch != "□":
                    by_p[p].append((line, i))
    ps_all = sorted(by_p)
    sims = []
    for _ in range(reps):
        ps = rng.sample(ps_all, n)
        k = 0
        for p in ps:
            line, i = rng.choice(by_p[p])
            k += occ_name(line, i, cfg, units)
        sims.append(k / n)
    sims.sort()
    return dict(mean=round(sum(sims) / reps, 4), q975=sims[int(0.975 * reps) - 1], max=sims[-1])


def occurrences(corpus):
    occ = defaultdict(list)
    for p, lines in corpus:
        for line in lines:
            for i, ch in enumerate(line):
                if ch != "□":
                    occ[ch].append((p, line, i))
    return occ


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    corpus = json.load(open(sys.argv[1], encoding="utf-8"))
    occ = occurrences(corpus)
    out = {}
    units_C, upieces = find_units(corpus, "")       # 只用原框架找单位
    units_E, upieces_E = find_units(corpus, "BD")    # 用扩充后的框架找单位
    out["units_C"] = sorted(("".join(k), len(upieces[k])) for k in units_C)
    out["units_E"] = sorted(("".join(k), len(upieces_E[k])) for k in units_E)
    print(f"两字单位：C {len(units_C)} 个，E {len(units_E)} 个")
    print("E 中含 沚 的单位:", [u for u in out["units_E"] if "沚" in u[0]])
    print("E 中含 [2lep3] 的单位:", [u for u in out["units_E"] if "[2lep3]" in u[0]])
    configs = {"A": ("", set()), "B": ("B", set()), "C": ("C", units_C), "D": ("D", set()), "E": ("BCD", units_E)}
    out["configs"] = {}
    for name, (cfg, units) in configs.items():
        tab = table_for(corpus, occ, cfg, units)
        n = len(tab)
        rates = sorted(k / m for k, m in tab.values())
        order = sorted(tab, key=lambda c: -tab[c][0] / tab[c][1])
        res = dict(n_chars=n, top20pct=int(n * 0.2), top5pct=int(n * 0.05),
                   median=rates[n // 2], mean=round(sum(rates) / n, 4),
                   target=dict(hit=tab["[2lep3]"][0], pieces=tab["[2lep3]"][1], rate=round(tab["[2lep3]"][0] / tab["[2lep3]"][1], 3), rank=rank(tab, "[2lep3]")),
                   controls={c: dict(hit=tab[c][0], pieces=tab[c][1], rate=round(tab[c][0] / tab[c][1], 3), rank=rank(tab, c)) for c in CONTROLS if c in tab},
                   top15=[(c, tab[c][0], tab[c][1]) for c in order[:15]],
                   pseudo=pseudo(corpus, cfg, units, "L28-" + name))
        out["configs"][name] = res
        t = res["target"]
        print(f"[{name}] {n} 字（前 20% = 前 {res['top20pct']} 名，前 5% = 前 {res['top5pct']} 名），中位数 {res['median']:.3f} 平均 {res['mean']:.3f}")
        print(f"   2lep3 {t['hit']}/{t['pieces']}={t['rate']} 第 {t['rank']} 名；伪字 {res['pseudo']}")
        print("   对照:", ", ".join(f"{c} {v['hit']}/{v['pieces']} 第{v['rank']}" for c, v in res["controls"].items()))
        print("   前 15:", " ".join(f"{c}{k}/{m}" for c, k, m in res["top15"]))
    # 错误注入（E）
    cfg, units = configs["E"]

    def erase(rows, pred):
        return [(p, ["□" if pred(line, i, j) else ch for j, ch in enumerate(line)], i) for p, line, i in rows]

    rows = erase(occ["[2lep3]"], lambda line, i, j: j != i and abs(j - i) <= 3)
    out["inject_2lep3_erased"] = [sum(occ_name(l, i, cfg, units) for _, l, i in rows), len(rows)]
    zhi_tab = {}
    rows = erase(occ["沚"], lambda line, i, j: j == i + 1 and line[j] in ("𪭑", "戓"))
    hit = {p for p, l, i in rows if occ_name(l, i, cfg, units)}
    out["inject_zhi_second_erased"] = [len(hit), len({p for p, _, _ in rows})]
    print("错误注入：2lep3 前后三字抹去后 NAME 次数", out["inject_2lep3_erased"], "；沚后𪭑/戓抹去后 NAME 片数", out["inject_zhi_second_erased"])
    # 2lep3 在 E 下新增的命中
    base = {(p, "".join(l), i) for p, l, i in occ["[2lep3]"] if occ_name(l, i, "", set())}
    newly = [(p, "".join(l)) for p, l, i in occ["[2lep3]"] if occ_name(l, i, cfg, units) and (p, "".join(l), i) not in base]
    zbase = {(p, "".join(l), i) for p, l, i in occ["沚"] if occ_name(l, i, "", set())}
    znew = [(p, "".join(l)) for p, l, i in occ["沚"] if occ_name(l, i, cfg, units) and (p, "".join(l), i) not in zbase]
    out["new_hits_2lep3"] = newly
    out["new_hits_zhi"] = znew
    print("2lep3 在 E 下新增命中:", newly)
    print("沚 在 E 下新增命中:", len(znew))
    json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), ensure_ascii=False, indent=1)


main()
