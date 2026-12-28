"""Independent re-scan of corpus.json for the 帚/戎 counts (v16aaa8). Standard library only.
Usage: python -I v16_scan.py corpus.json
Works on token lists within one line; never joins lines, never fills gaps."""
import json, sys, collections

corpus = json.load(open(sys.argv[1], encoding="utf-8"))
lines = [(p, i + 1, toks) for p, ls in corpus for i, toks in enumerate(ls)]
out = []
def say(*a):
    out.append(" ".join(str(x) for x in a))

def txt(t):
    return "".join(t)

# 1. 帚 occurrences
occ = [(p, i, j) for p, i, t in lines for j, x in enumerate(t) if x == "帚"]
say("帚 tokens:", len(occ), "pieces:", len({p for p, _, _ in occ}))
multi = sorted({x for _, _, t in lines for x in t if "帚" in x and x != "帚"})
say("tokens containing 帚 other than 帚:", multi)
nxt = collections.Counter()
for p, i, t in lines:
    for j, x in enumerate(t):
        if x == "帚":
            nxt[t[j + 1] if j + 1 < len(t) else "<END>"] += 1
say("next after 帚 (top 15):", nxt.most_common(15))

def bigram(a, b):
    return [(p, i, txt(t)) for p, i, t in lines if any(t[k] == a and t[k + 1] == b for k in range(len(t) - 1))]

for a, b in [("帚", "不"), ("帚", "弗"), ("帚", "允"), ("帚", "其"), ("帚", "勿"), ("帚", "隹"),
             ("不", "戎"), ("弗", "戎"), ("勿", "戎"), ("毋", "戎"), ("弜", "戎"), ("戎", "不"), ("戎", "于")]:
    r = bigram(a, b)
    say(f"{a}{b}: {len(r)}", r)
for p, i, t in lines:
    for k in range(1, len(t) - 1):
        if t[k] == "戎" and t[k + 1] == "于":
            say("  戎于 preceded by:", t[k - 1], p, i)
# string cross-check
say("string-join cross-check 帚不/不戎/戎于:", sum(txt(t).count("帚不") for _, _, t in lines),
    sum(txt(t).count("不戎") for _, _, t in lines), sum(txt(t).count("戎于") for _, _, t in lines))
rong_prev = collections.Counter(t[k - 1] if k else "<START>" for _, _, t in lines for k, x in enumerate(t) if x == "戎")
say("戎 total:", sum(rong_prev.values()), "prev top 12:", rong_prev.most_common(12))

# 2. four-cell
def seq(s):
    return sorted({p for p, i, t in lines if any(t[k:k + len(s)] == s for k in range(len(t) - len(s) + 1))},
                  key=lambda x: (x[:2], int(x.lstrip("HD"))))
for Y in ["往", "戎"]:
    for s in [["帚", Y], ["帚", "好", Y], ["帚", "不", Y], ["帚", "好", "不", Y]]:
        say("four-cell", txt(s), seq(s))

# 3. 帚X不Y
combos = collections.defaultdict(list)
for p, i, t in lines:
    for k in range(len(t) - 3):
        if t[k] == "帚" and t[k + 2] == "不":
            combos[(t[k + 1], t[k + 3])].append(p)
say("帚X不Y combos:", len(combos), dict(combos))
for (X, Y) in combos:
    say(f"  X={X} Y={Y}: 帚Y={len(seq(['帚', Y]))} 帚XY={len(seq(['帚', X, Y]))} 帚不Y={len(seq(['帚', '不', Y]))}")
buwang = collections.Counter(t[k - 1] if k else "<START>" for _, _, t in lines for k in range(len(t) - 1) if t[k] == "不" and t[k + 1] == "往")
say("prev of 不往:", buwang.most_common())

# 4. quoted lines
for piece in ["H2643", "H2641", "H2836", "H176", "H17380", "H7006", "H7005", "H2854", "H6996", "H7008",
              "H7760", "H7003", "H2835", "H7007", "H6890", "H6891", "H7756", "H32896", "H32897", "H2642", "H2837", "H3727"]:
    for p, i, t in lines:
        if p == piece and ("帚" in t or "戎" in t):
            say("line", p, i, txt(t))
print("\n".join(out))
