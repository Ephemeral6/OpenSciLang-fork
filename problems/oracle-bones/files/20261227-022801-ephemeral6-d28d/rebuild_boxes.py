#!/usr/bin/env python3
"""从 OBIMD 原标注 data.json 独立重建“帚好”“帚不”的字框并分类。只用标准库。
用法：python -I rebuild_boxes.py data.json corpus.json [boxes.tsv] [--shift]
  --shift  负对照：对齐时故意把今字错开一位
标签到今字的对应：把 data.json 每片各组（按出现顺序，组内按 OrderNumber）与 corpus.json 同片各行逐一对齐，
长度相同的行逐位建立“标签 -> 今字”；Label 为空的位置对应 □。"""
import json, sys
from collections import Counter, defaultdict

def groups(e):
    out = []
    for g in e["RecordUtilSentenceGroupVoList"]:
        cs = sorted(g["RecordUtilOracleCharVoList"], key=lambda c: c["OrderNumber"])
        out.append(cs)
    return out

def box(c):
    return tuple(int(x) for x in c["Position"].split(","))

def classify(a, b):
    l1, t1, w1, h1 = a; l2, t2, w2, h2 = b
    r1, b1, r2, b2 = l1 + w1, t1 + h1, l2 + w2, t2 + h2
    hov = l2 < r1 and l1 < r2
    if l2 >= r1 and b2 <= t1:
        return "右上"
    if hov and t2 >= b1:
        return "下方横向有重合"
    if hov and b2 <= t1:
        return "上方横向有重合"
    return "其他"

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    D = json.load(open(sys.argv[1], encoding="utf-8"))
    C = dict(json.load(open(sys.argv[2], encoding="utf-8")))
    votes = defaultdict(Counter)
    aligned = mism = 0
    for e in D:
        lines = C.get(e["RubbingName"])
        gs = groups(e)
        if lines is None or len(lines) != len(gs):
            mism += 1
            continue
        for cs, line in zip(gs, lines):
            if len(cs) != len(line):
                mism += 1
                continue
            aligned += 1
            seq = line[1:] + line[:1] if "--shift" in sys.argv else line
            for c, ch in zip(cs, seq):
                if c["Label"]:
                    votes[c["Label"]][ch] += 1
    lab = {k: v.most_common(1)[0][0] for k, v in votes.items()}
    amb = sum(len(v) > 1 for v in votes.values())
    print(f"对齐的行 {aligned}，未对齐的片或行 {mism}，标签 {len(lab)}，多义标签 {amb}")
    rows = []
    for e in D:
        for gi, cs in enumerate(groups(e), 1):
            chars = [lab.get(c["Label"], "□") if c["Label"] else "□" for c in cs]
            for i in range(len(cs) - 1):
                if chars[i] == "帚" and chars[i + 1] in ("好", "不"):
                    rows.append((e["RubbingName"], gi, i + 1, "帚" + chars[i + 1], box(cs[i]), box(cs[i + 1]), classify(box(cs[i]), box(cs[i + 1]))))
    cnt = Counter((r[3], r[6]) for r in rows)
    print("行数:", Counter(r[3] for r in rows))
    for k in sorted(cnt):
        print(" ", k, cnt[k])
    for r in rows:
        if r[3] == "帚不" or r[6] == "右上":
            print(" ", r[0], r[1], r[2], r[3], ",".join(map(str, r[4])), ",".join(map(str, r[5])), r[6])
    if len(sys.argv) > 3 and sys.argv[3] != "--shift":
        theirs = {}
        with open(sys.argv[3], encoding="utf-8") as f:
            next(f)
            for ln in f:
                p, li, pos, nb, b1, b2, cl = ln.rstrip("\n").split("\t")
                theirs[(p, int(li), int(pos), nb)] = (b1, b2, cl)
        mine = {(r[0], r[1], r[2], r[3]): (",".join(map(str, r[4])), ",".join(map(str, r[5])), r[6]) for r in rows}
        print(f"与 boxes.tsv 比较：本次 {len(mine)} 行，表中 {len(theirs)} 行，键相同 {len(set(mine) & set(theirs))}")
        diff = [k for k in set(mine) | set(theirs) if mine.get(k) != theirs.get(k)]
        print("不同的行:", len(diff))
        for k in sorted(diff)[:20]:
            print("  ", k, mine.get(k), theirs.get(k))

main()
