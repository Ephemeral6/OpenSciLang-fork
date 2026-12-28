"""Extra checks for bbe3: readings of fbca's "before 用" control, pieces, duplicates, error injection.

Usage: python -I -X utf8 extra_check.py corpus.json   (hy_check.py must be in the same directory)
"""
import copy
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hy_check as h  # noqa: E402

c = json.load(open(sys.argv[1], encoding="utf-8"))


def s(cc, chars=h.ANIMALS):
    sel = [p for p in h.pairs(cc) if 1 <= p[2] <= 4]
    return h.summary([p[3] for p in sel], chars), sel


base, sel = s(c)
Ld = Counter(len(p[3]) for p in sel)


def run(name, cond):
    w = {L: [] for L in range(1, 5)}
    for _, ls in c:
        for l in ls:
            for u, t in enumerate(l):
                if t != "用":
                    continue
                for L in range(1, 5):
                    a = u - L
                    if a < 0 or not cond(l, a, u):
                        continue
                    w[L].append(l[a:u])
    print("before-用 [%s]: weighted=%.4f segs=%d" % (name, h.weighted(w, Ld, len(sel)), sum(len(v) for v in w.values())))


run("no 叀 in window", lambda l, a, u: "叀" not in l[a:u])
run("token before !=叀 or line start, no 叀 in window", lambda l, a, u: (a == 0 or l[a - 1] != "叀") and "叀" not in l[a:u])
run("token before exists and !=叀", lambda l, a, u: a >= 1 and l[a - 1] != "叀")
run("token before exists and !=叀, no 叀 in window", lambda l, a, u: a >= 1 and l[a - 1] != "叀" and "叀" not in l[a:u])

print("pieces", len({p[0] for p in sel}), "; pieces with an animal pair", len({p[0] for p in sel if h.animal(p[3])}))
dup = Counter((p[0], tuple(p[4])) for p in sel)
print("identical paired lines in the same piece:", [(k[0], "".join(k[1]), v) for k, v in dup.items() if v > 1])
for pid, ls in c:
    if pid == "HD459":
        print("HD459 lines with 叀:", ["/".join(l) for l in ls if "叀" in l])
ca = copy.deepcopy(c)
for e in ca:
    if e[0] == "HD459":
        e[1] = [[t for t in l if t not in ("牝", "豕")] for l in e[1]]
print("inject (a) drop 牝/豕 tokens in HD459:", s(ca)[0])
cb = copy.deepcopy(c)
cb.append(["TEST", [["叀", "[abcde]", "用"]]])
print("inject (b) add line 叀[abcde]用:", s(cb)[0])
print("inject (c) animal list without 牛:", s(c, h.ANIMALS - {"牛"})[0])
