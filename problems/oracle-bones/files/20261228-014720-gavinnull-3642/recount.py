#!/usr/bin/env python3
"""Independent recount for the oracle-bones record 20261224-154630-uknownperson-aeb7.
Usage: python3 recount.py path/to/corpus.json
corpus.json: list of [piece, [line, ...]], each line a list of tokens."""
import json, sys
from collections import Counter

pieces = json.load(open(sys.argv[1], encoding="utf-8"))
S = "[7b9lf]"
txt = lambda line: "".join(line)


def rows_with(tok):
    return [(p, l) for p, ls in pieces for l in ls if tok in l]


print("== rows/pieces containing token ==")
for tok in ("光", "羴", S):
    r = rows_with(tok)
    print(tok, "rows", len(r), "pieces", len({p for p, _ in r}))

print("\n== every row with 光 ==")
for p, l in rows_with("光"):
    print(p, txt(l), "| 獲羌" if "獲" in l and "羌" in l else "")

print("\n== every row with 羴; marks 戎/翦 on the row and on the piece ==")
for p, l in rows_with("羴"):
    onpiece = {t for ls in dict(pieces)[p] for t in ls}
    print(p, txt(l), "row:", [t for t in ("戎", "翦") if t in l],
          "piece:", [t for t in ("戎", "翦") if t in onpiece])

print("\n== X獲羌: subject = nearest token before 獲 after skipping negation/modal tokens ==")
SKIP = set("不弗其亡允")
subj = Counter()
for p, ls in pieces:
    for l in ls:
        for i in range(len(l) - 1):
            if l[i] == "獲" and l[i + 1] == "羌":
                j = i - 1
                while j >= 0 and l[j] in SKIP:
                    j -= 1
                s = l[j] if j >= 0 else "^"
                subj[s] += 1
                print(f"  {p} {txt(l)} -> {s}")
print("subjects:", subj.most_common())

print("\n== 戉/臿/光/7b9lf right after 翦 or 戎 (object side), and right before (subject side) ==")
for name in ("戉", "臿", "光", S):
    after, before = [], []
    for p, ls in pieces:
        for l in ls:
            for i, t in enumerate(l):
                if t in ("翦", "戎"):
                    nxt = l[i + 1:i + 3]
                    if name in nxt:  # direct object, or after 于
                        after.append(f"{p} {txt(l)}")
                    prv = l[max(0, i - 3):i]
                    if name in prv:
                        before.append(f"{p} {txt(l)}")
    print(name, "after:", len(after), "before:", len(before))
    for x in sorted(set(after)):
        print("   after ", x)
    for x in sorted(set(before)):
        print("   before", x)

print("\n== 7b9lf with 光: same row / same piece ==")
for p, ls in pieces:
    toks = {t for l in ls for t in l}
    if S in toks and "光" in toks:
        same = [txt(l) for l in ls if S in l and "光" in l]
        print(p, "same-row:", same, "| piece rows with 光:", [txt(l) for l in ls if "光" in l])

print("\n== quoted rows ==")
for p, q in (("H184", "光不其獲羌"), ("H20227", "丙申□[7b9lf]□光□"),
             ("H7008", "□王貞[7b9lf]弗戎于光"), ("H6373", "□卜殻貞𢀛方允翦戉")):
    rows = [txt(l) for l in dict(pieces).get(p, [])]
    print(p, q, "exact" if q in rows else ("substring" if any(q in r for r in rows) else "MISSING"), rows)
