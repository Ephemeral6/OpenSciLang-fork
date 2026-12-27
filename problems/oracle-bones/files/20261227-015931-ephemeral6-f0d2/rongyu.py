"""复核 7084 中可数的部分，并查“于 X”中 X 在别处的位置。在仓库根目录运行：python3 rongyu.py
只用标准库，读 problems/oracle-bones/data/corpus.json。"""
import json, sys
from collections import Counter
sys.stdout.reconfigure(encoding="utf-8")
c = json.load(open("problems/oracle-bones/data/corpus.json", encoding="utf-8"))
lines = [(p, l) for p, ls in c for l in ls]
S = lambda l: "".join(l)
def find(t): return [(p, S(l)) for p, l in lines if t in S(l)]
for t in ["其翦", "弗戎", "戎于", "翦于", "征于", "伐于", "圍于"]:
    r = find(t); print(t, len(r), "条", len({p for p, _ in r}), "片")
# 戎 后一字的分布
nxt = Counter()
for p, l in lines:
    for i, ch in enumerate(l):
        if ch == "戎":
            nxt[l[i + 1] if i + 1 < len(l) else "$"] += 1
print("戎 后一字", nxt.most_common())
# 位置探针：X 前一字为 在 / 于 / 令乎；X 后一字为 獲 / 其 / 弗 / 不
def probe(x):
    pre, post = Counter(), Counter()
    for p, l in lines:
        for i, ch in enumerate(l):
            if ch == x:
                pre[l[i - 1] if i else "^"] += 1
                post[l[i + 1] if i + 1 < len(l) else "$"] += 1
    return dict(n=sum(pre.values()), 在=pre["在"], 于=pre["于"], 令乎=pre["令"] + pre["乎"], pre=pre.most_common(6), post=post.most_common(6))
for x in ["光", "[7b9lf]", "商", "雀", "沚", "羴", "䖵"]:
    print(x, probe(x))
