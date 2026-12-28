"""Scan 2 splittings x first/all x all closed gap intervals within [0, 12]."""
import json
import sys

from recount_zy import pairs, summarize

corpus = json.load(open(sys.argv[1], encoding="utf-8"))
hits, n, mx = [], 0, 0
for split in (False, True):
    for allp in (False, True):
        for lo in range(13):
            for hi in range(lo, 13):
                n += 1
                s, _ = summarize(pairs(corpus, split, lo, hi, allp))
                if s[0] == 137 and s[1] == 44:
                    hits.append(("split" if split else "orig", "all" if allp else "first", lo, hi))
                if hi <= 4:
                    mx = max(mx, s[2])
print("combinations:", n)
print("combinations giving total 137 and animal 44:", hits)
print("max suspect pairs over combinations with gap <= 4:", mx)
