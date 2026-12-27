"""Compare my per-pair decisions with the record's lists. Usage: compare.py cert.jsonl claimed.json [deep.json]"""
import json, sys
from collections import Counter, defaultdict
cert = [json.loads(l) for l in open(sys.argv[1])]
claimed = json.load(open(sys.argv[2]))
deep = {}
if len(sys.argv) > 3:
    for d in json.load(open(sys.argv[3])):
        deep[(d["model"], d["row1"])] = d["ok"]
state, binof = {}, {}
for r in cert:
    s = r["state"]
    if s == "U" and deep.get((r["model"], r["row1"])):
        s = "N*"          # certified by the deep run
    state[(r["model"], r["row1"])] = s
    binof[r["row1"]] = r["bin"]
for m in ("e", "a", "x07", "x56", "e160", "a160"):
    mine = {k[1] for k, s in state.items() if k[0] == m and s in ("N", "N*")}
    und = {k[1] for k, s in state.items() if k[0] == m and s == "U"}
    cl = set(claimed[m])
    print(f"{m}: mine N={len(mine)} (+{len(und)} undecided), record N={len(cl)}, "
          f"only mine={sorted(mine - cl)}, only record={sorted(cl - mine - und)}, undecided={sorted(und)}")
# EDR3 -> DR4 transitions by bin
tab = defaultdict(Counter)
for row1, b in binof.items():
    o = state[("e", row1)].startswith("N")
    n = state[("a", row1)].startswith("N")
    t = tab[b]
    t["pairs"] += 1; t["old"] += o; t["both"] += o and n; t["exit"] += o and not n; t["enter"] += n and not o; t["new"] += n
for b in sorted(tab, key=lambda s: int(s.split("-")[0])) + ["all"]:
    t = tab[b] if b != "all" else sum(tab.values(), Counter())
    print(b, *(t[k] for k in ("pairs", "old", "both", "exit", "enter", "new")))
