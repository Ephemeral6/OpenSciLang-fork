# 在仓库根目录运行：python3 problems/oracle-bones/files/20261228-030052-gavinnull-12d4/probe.py
# 只读 problems/oracle-bones/data/corpus.json，结果打印到标准输出（标准库）。
import json, sys, collections
from pathlib import Path

src = sys.argv[1] if len(sys.argv) > 1 else "problems/oracle-bones/data/corpus.json"
d = json.loads(Path(src).read_text(encoding="utf-8"))
lines = [(p, toks) for p, ins in d for toks in ins]
print("inscriptions", len(lines))
for pair in ["伐于", "翦于", "征于", "圍于", "戎于", "弗戎", "其翦"]:
    hits = [(p, "".join(t)) for p, t in lines if pair in "".join(t)]
    print(pair, len(hits), "lines", len({h[0] for h in hits}), "pieces")
    if pair in ("伐于", "圍于"):
        for h in hits:
            print("   ", h[0], h[1])
for tgt in ["光", "[7b9lf]", "商", "雀", "羴"]:
    n = 0; prev = collections.Counter(); nxt = collections.Counter()
    for p, t in lines:
        for i, x in enumerate(t):
            if x == tgt:
                n += 1
                prev[t[i - 1] if i else "^"] += 1
                nxt[t[i + 1] if i + 1 < len(t) else "$"] += 1
    print(tgt, "tokens", n, "| after 于", prev["于"], "after 在", prev["在"],
          "after 令/乎", prev["令"] + prev["乎"])
    print("   prev", prev.most_common(8))
    print("   next", nxt.most_common(8))
nx = collections.Counter()
for p, t in lines:
    for i, x in enumerate(t):
        if x == "戎":
            nx[t[i + 1] if i + 1 < len(t) else "$"] += 1
print("after 戎", sum(nx.values()), nx.most_common())
