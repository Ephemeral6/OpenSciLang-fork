#!/usr/bin/env python3
"""Sensitivity of the 2lep3 rank to the piece threshold (NAME and NARROW frames).
Usage: python sens.py corpus.json DIR_CONTAINING_recheck.py"""
import json, sys
from collections import defaultdict
sys.path.insert(0, sys.argv[2])
from recheck import frames

data = json.load(open(sys.argv[1], encoding="utf-8"))
pieces = defaultdict(set)
hit = defaultdict(lambda: defaultdict(set))
for piece, lines in data:
    for line in lines:
        for i, ch in enumerate(line):
            if ch != "□":
                pieces[ch].add(piece)
                for f in frames(line, i):
                    hit[ch][f].add(piece)
for key in ("NAME", "NARROW"):
    for m in (3, 5, 8, 10, 15, 20, 30, 40):
        big = [c for c in pieces if len(pieces[c]) >= m]
        rows = sorted(((len(hit[c][key]) / len(pieces[c]), c) for c in big), reverse=True)
        order = [c for _, c in rows]
        above = ", ".join(f"{c} {len(hit[c][key])}/{len(pieces[c])}" for _, c in rows[:order.index("[2lep3]")])
        print(f"{key} pieces>={m}: {len(big)} chars, 2lep3 rank {order.index('[2lep3]') + 1}; above: {above[:300]}")
