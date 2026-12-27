#!/usr/bin/env python3
"""独立复算 df00 的框架排名（只用标准库）。
用法：python -I verify_frames.py corpus.json out.json
框架按 e772/df00 记录正文的文字描述重写，未参考其程序。
"""
import json, random, sys
from collections import Counter, defaultdict

corpus = json.load(open(sys.argv[1], encoding="utf-8"))
sys.stdout.reconfigure(encoding="utf-8")
GAP = "□"
FRAMECH = set("令乎比叀叶以率弗其翦于在自")
STOP = FRAMECH | {"貞", "卜", GAP}


def tok(line, j):
    return line[j] if 0 <= j < len(line) else None


def frame_at(line, s, e, opts):
    """单位占 line[s..e]（含两端），判断其外侧上下文是否落在框架里。"""
    p1, n1, n2 = tok(line, s - 1), tok(line, e + 1), tok(line, e + 2)
    cmd = p1 in ("令", "乎") or (p1 == "叀" and n1 == "令")
    if opts.get("bi") and p1 == "比":
        cmd = True
    agt = n1 in ("叶", "以", "率") or (n1, n2) in (("弗", "其"), ("弗", "翦"), ("其", "翦"))
    if opts.get("wh") and (n1, n2) in (("亡", "害"), ("不", "昷")):
        agt = True
    return cmd or agt


def pick_units(opts, minp=2):
    """两字单位：两字都不在 STOP 中，整体处于框架位置的片数 >= minp。"""
    hit = defaultdict(set)
    for piece, lines in corpus:
        for line in lines:
            for i in range(len(line) - 1):
                a, b = line[i], line[i + 1]
                if a in STOP or b in STOP:
                    continue
                if frame_at(line, i, i + 1, opts):
                    hit[(a, b)].add(piece)
    return {u for u, s in hit.items() if len(s) >= minp}


def name_at(line, i, opts, units):
    if frame_at(line, i, i, opts):
        return True
    if units:
        if i + 1 < len(line) and (line[i], line[i + 1]) in units and frame_at(line, i, i + 1, opts):
            return True
        if i >= 1 and (line[i - 1], line[i]) in units and frame_at(line, i - 1, i, opts):
            return True
    return False


def table(opts, units, mutate=None):
    pieces_of, named = defaultdict(set), defaultdict(set)
    for piece, lines in corpus:
        for line in lines:
            if mutate:
                line = mutate(line)
            for i, ch in enumerate(line):
                if ch == GAP:
                    continue
                pieces_of[ch].add(piece)
                if name_at(line, i, opts, units):
                    named[ch].add(piece)
    big = {c: (len(named[c]), len(pieces_of[c])) for c in pieces_of if len(pieces_of[c]) >= 20}
    return big, named, pieces_of


def rank(big, c):
    r = big[c][0] / big[c][1]
    return 1 + sum(1 for k, v in big.items() if v[0] / v[1] > r)


def pseudo(opts, units, reps=1000, k=66, seed=1):
    rng = random.Random(seed)
    slots = defaultdict(list)
    for pi, (piece, lines) in enumerate(corpus):
        for li, line in enumerate(lines):
            for i, ch in enumerate(line):
                if ch != GAP:
                    slots[pi].append((li, i))
    keys = [p for p in slots]
    vals = []
    for _ in range(reps):
        n = 0
        for pi in rng.sample(keys, k):
            li, i = rng.choice(slots[pi])
            n += name_at(corpus[pi][1][li], i, opts, units)
        vals.append(n / k)
    vals.sort()
    return {"mean": sum(vals) / reps, "q975": vals[int(0.975 * reps) - 1], "max": vals[-1]}


CONFIGS = {
    "A": {},
    "B": {"bi": True},
    "C": {"units": True},
    "D": {"wh": True},
    "E": {"bi": True, "wh": True, "units": True},
    # 本复核另加：只有 B+D、不含两字单位
    "BD": {"bi": True, "wh": True},
}
TRACK = ["[2lep3]", "沚", "雀", "畢", "戉", "般", "乘", "望"]
out = {}
for name, cfg in CONFIGS.items():
    opts = {k: v for k, v in cfg.items() if k != "units"}
    units = pick_units(opts if name == "E" else {}) if cfg.get("units") else set()
    big, named, pof = table(opts, units)
    order = sorted(big, key=lambda c: -big[c][0] / big[c][1])
    res = {
        "n_units": len(units),
        "n_chars": len(big),
        "track": {c: [big[c][0], big[c][1], rank(big, c)] for c in TRACK if c in big},
        "top10": [[c, *big[c], rank(big, c)] for c in order[:10]],
        "mean_ratio": round(sum(v[0] / v[1] for v in big.values()) / len(big), 4),
        "pseudo": pseudo(opts, units),
        "units_with_zhi": sorted("".join(u) for u in units if "沚" in u),
        "units_with_2lep3": sorted("".join(u) for u in units if "[2lep3]" in u),
    }
    if name in ("B", "E"):
        res["zhi_new_pieces"] = sorted(named["沚"] - out["A"]["_zhi"]) if "A" in out else None
    if name == "A":
        res["_zhi"] = named["沚"]
        res["_lep"] = named["[2lep3]"]
    if name == "E":
        res["lep_new_pieces"] = sorted(named["[2lep3]"] - out["A"]["_lep"])
    out[name] = res
    print(name, "units", len(units), "chars", len(big), res["track"], "pseudo", res["pseudo"], "mean", res["mean_ratio"])
    print("  top10", res["top10"])

for k in ("A",):
    out[k]["_zhi"] = sorted(out[k]["_zhi"])
    out[k]["_lep"] = sorted(out[k]["_lep"])

# 敏感性 1：门槛从 20 片改为 10/30/40 片时，E 下 2lep3 的名次
sens = {}
optsE = {"bi": True, "wh": True}
unitsE = pick_units(optsE)
bigE, namedE, pofE = table(optsE, unitsE)
for thr in (10, 30, 40):
    sub = {c: v for c, v in bigE.items() if v[1] >= thr}
    if thr < 20:
        sub = {}
        for c in pofE:
            if len(pofE[c]) >= thr:
                sub[c] = (len(namedE[c]), len(pofE[c]))
    sens[f"min{thr}"] = {"n": len(sub), "2lep3": rank(sub, "[2lep3]"), "沚": rank(sub, "沚") if "沚" in sub else None}
# 敏感性 2：E 下两字单位门槛改为 3 片
u3 = pick_units(optsE, minp=3)
b3, _, _ = table(optsE, u3)
sens["unit_min3"] = {"n_units": len(u3), "2lep3": rank(b3, "[2lep3]"), "沚": [*b3["沚"], rank(b3, "沚")]}
# “比”后面接哪些字（看“比”框架会额外收进哪些字）
cnt_prev = Counter()
for piece, lines in corpus:
    for line in lines:
        for i in range(1, len(line)):
            if line[i - 1] == "比":
                cnt_prev[line[i]] += 1
sens["tokens_after_比_top"] = cnt_prev.most_common(15)
print("sens", sens)
# 错误注入：E 下把“沚”后的“𪭑”“戓”换成□
def wipe(line):
    return [GAP if (j > 0 and line[j - 1] == "沚" and t in ("𪭑", "戓")) else t for j, t in enumerate(line)]
bw, _, _ = table(optsE, unitsE, mutate=wipe)
sens["E_wipe_zhi_suffix"] = [*bw["沚"], rank(bw, "沚")]
# 错误注入：E 下把 2lep3 前后各三字抹成□
def wipe_lep(line):
    idx = [j for j, t in enumerate(line) if t == "[2lep3]"]
    line = list(line)
    for j in idx:
        for d in (-3, -2, -1, 1, 2, 3):
            if 0 <= j + d < len(line) and line[j + d] != "[2lep3]":
                line[j + d] = GAP
    return line
bl, _, _ = table(optsE, unitsE, mutate=wipe_lep)
sens["E_wipe_lep_context"] = [*bl["[2lep3]"], rank(bl, "[2lep3]")]
print("inject", sens["E_wipe_zhi_suffix"], sens["E_wipe_lep_context"])
out["sensitivity"] = sens
json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), ensure_ascii=False, indent=1)
