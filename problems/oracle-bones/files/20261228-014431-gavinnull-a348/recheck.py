#!/usr/bin/env python3
"""Recheck of b1dc / 306e figures in corpus.json: 帚 contexts, 戎于, 望乘帚/望乘歸,
不/弗 + 戎/翦, and 令…歸 / 令…帚 frames. Standard library only.
Usage: python3 -I recheck.py problems/oracle-bones/data/corpus.json
"""
import json, sys
from collections import Counter

pieces = json.load(open(sys.argv[1], encoding="utf-8"))
lines = [(p, ln) for p, ls in pieces for ln in ls]
s = "".join
print("pieces", len(pieces), "lines", len(lines))

# 1. 帚 tokens and the token after it
after, bu = Counter(), []
for p, ln in lines:
    for i, t in enumerate(ln):
        if t == "帚":
            nx = ln[i + 1] if i + 1 < len(ln) else "$"
            after[nx] += 1
            if nx == "不":
                bu.append((p, s(ln)))
print("帚 tokens", sum(after.values()))
print("after top10", after.most_common(10))
print("帚+不", bu)


# 2. consecutive token patterns (one hit per line)
def find(seq):
    return [(p, s(ln)) for p, ln in lines
            if any(ln[i:i + len(seq)] == list(seq) for i in range(len(ln) - len(seq) + 1))]


for pat in ["戎于", "望乘帚", "望乘歸", "帚允", "不戎", "弗戎", "不翦", "弗翦"]:
    r = find(pat)
    print(pat, len(r), r)

neg = [(p, s(ln)) for p, ln in lines
       if any(ln[i] in ("不", "弗") and ln[i + 1] in ("戎", "翦") for i in range(len(ln) - 1))]
print("不/弗 + 戎/翦 lines (union)", len(neg))
print("歸 tokens", sum(ln.count("歸") for _, ln in lines), "婦 tokens", sum(ln.count("婦") for _, ln in lines))

# 3. frames 令 … 歸 and 令 … 帚 within one line
for w in ("歸", "帚"):
    r = [(p, s(ln)) for p, ln in lines if "令" in ln and w in ln and ln.index("令") < ln.index(w)]
    print(f"令…{w} lines", len(r), "pieces", len({p for p, _ in r}))
    for x in r:
        print("  ", *x)

# 4. pieces read
D = dict(pieces)
for k in ["H2835", "H5495", "H7005", "H7006", "H7007", "H7008", "H7760", "H32896", "H32897", "H32929"]:
    print(k, [s(ln) for ln in D.get(k, [])])
