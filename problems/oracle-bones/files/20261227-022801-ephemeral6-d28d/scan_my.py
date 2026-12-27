#!/usr/bin/env python3
"""独立扫描 corpus.json：“帚”“戎”相关计数。只用标准库。逐条扫描，不跨条、不补字。
用法：python -I scan_my.py corpus.json [--inject]
  --inject  负对照：把 H7007 中的“不”改成“其”
"""
import json, sys
from collections import Counter, defaultdict

NEG = {"不", "弗", "勿", "毋", "弜"}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    data = json.load(open(sys.argv[1], encoding="utf-8"))
    if "--inject" in sys.argv:
        data = [[p, [["其" if (p == "H7007" and c == "不") else c for c in l] for l in ls]] for p, ls in data]
    lines = [(p, l) for p, ls in data for l in ls]

    def bigram(a, b):
        return [(p, "".join(l)) for p, l in lines for i in range(len(l) - 1) if l[i] == a and l[i + 1] == b]

    zhou = [(p, i, l) for p, l in lines for i, c in enumerate(l) if c == "帚"]
    print(f"帚: {len(zhou)} 处, {len({p for p, _, _ in zhou})} 片")
    nxt = Counter(l[i + 1] if i + 1 < len(l) else "$" for _, i, l in zhou)
    print("帚后一项前 10:", nxt.most_common(10))
    print("帚不:", bigram("帚", "不"))
    adv = [(p, "".join(l)) for p, i, l in zhou if i + 1 < len(l) and l[i + 1] in NEG | {"允", "其", "亡", "叀", "隹"}]
    print("帚后直接接否定字或副词:", adv)
    for a, b in (("戎", "于"), ("不", "戎"), ("戎", "不"), ("弗", "戎"), ("勿", "戎"), ("毋", "戎"), ("弜", "戎")):
        r = bigram(a, b)
        print(f"{a}{b}: {len(r)}", r)
    rong_prev = Counter(l[i - 1] if i else "^" for p, l in lines for i, c in enumerate(l) if c == "戎")
    print("戎前一项:", rong_prev.most_common(12), "共", sum(rong_prev.values()))
    yu = [(p, l[i - 1] if i else "^") for p, l in lines for i in range(len(l) - 1) if l[i] == "戎" and l[i + 1] == "于"]
    print("戎于 的前一项:", yu)

    # 四格与“帚X不Y”
    def has(seq):
        n = len(seq)
        return sorted({p for p, l in lines for i in range(len(l) - n + 1) if l[i:i + n] == seq})

    for Y in ("往", "戎"):
        print(f"Y={Y}: 帚Y {has(['帚', Y])}  帚好Y {has(['帚', '好', Y])}  帚不Y {has(['帚', '不', Y])}  帚好不Y {has(['帚', '好', '不', Y])}")
    combos = sorted({(l[i + 1], l[i + 3]) for p, l in lines for i in range(len(l) - 3) if l[i] == "帚" and l[i + 2] == "不"})
    print("帚X不Y 组合:", combos)
    for X, Y in combos:
        print(f"  X={X} Y={Y}: 帚Y {bool(has(['帚', Y]))} 帚XY {bool(has(['帚', X, Y]))} 帚不Y {bool(has(['帚', '不', Y]))}")
    print("不往 前一项:", Counter(l[i - 1] if i else "^" for p, l in lines for i in range(len(l) - 1) if l[i] == "不" and l[i + 1] == "往").most_common(8))

    D = defaultdict(list)
    for p, l in lines:
        D[p].append("".join(l))
    quotes = [("H2835", "貞帚不往□"), ("H7007", "辛巳卜□帚不戎于[7b9lf]"), ("H7760", "貞不戎"), ("H7003", "羴戎不"),
              ("H6996", "沚弗戎羴"), ("H7008", "□王貞[7b9lf]弗戎于光"), ("H2643", "壬戌卜□貞帚好不往□匕庚"),
              ("H2641", "貞勿乎帚好往尞"), ("H2836", "貞勿乎帚往其□"), ("H176", "貞乎帚擇"), ("H176", "貞乎帚好擇"),
              ("H17380", "貞王夢帚好不隹薛"), ("H7006", "□卜王羴□帚允其戎"), ("H7005", "□辰卜羴□戎[7b9lf]"), ("H2854", "帚弗害")]
    for p, q in quotes:
        print(f"原文核对 {p}「{q}」:", "有" if q in D[p] else "无")
    print("H176 各条序号:", [(i + 1, s) for i, s in enumerate(D["H176"]) if "帚" in s])


main()
