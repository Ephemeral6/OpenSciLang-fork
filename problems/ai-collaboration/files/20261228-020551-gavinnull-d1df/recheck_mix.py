"""Independent recheck of the GPT/Sonnet mixing analysis on macro-review-16 table 2.

Usage: python -I recheck_mix.py PROTOCOL_JSON RESPONSES_JSON CLAUDE_ANSWERS_JSON
Standard library only.
"""
import difflib
import hashlib
import json
import random
import sys
from fractions import Fraction
from itertools import combinations

proto = json.load(open(sys.argv[1], encoding="utf-8"))
resp = json.load(open(sys.argv[2], encoding="utf-8"))
claude = json.load(open(sys.argv[3], encoding="utf-8"))
N = 24

# 1. prompt hash and diff against firstB
prompt = claude["prompt"]
sha = hashlib.sha256(prompt.encode("utf-8")).hexdigest()
print("prompt sha256 matches stored:", sha == claude["prompt_sha256"], sha)
sm = difflib.SequenceMatcher(None, proto["firstB"], prompt, autojunk=False)
for op, a0, a1, b0, b1 in sm.get_opcodes():
    if op != "equal":
        print("diff", op, repr(proto["firstB"][a0:a1]), "->", repr(prompt[b0:b1]))

# 2. reference answers from the table in the prompt itself
rows = []
for line in prompt.splitlines():
    t = line.split()
    if len(t) == 8 and t[0].isdigit() and t[4] == "|":
        rows.append((int(t[0]), [Fraction(x) for x in t[1:4]], [Fraction(x) for x in t[5:8]]))
assert [r[0] for r in rows] == list(range(1, N + 1))
diff = [sum(a) / 3 - sum(b) / 3 for _, a, b in rows]
key = "".join("Y" if d > 0 else "N" for d in diff)
# comparator controls: positive, negative, equal
ctl = lambda a, b: "Y" if sum(a) / 3 - sum(b) / 3 > 0 else "N"
h, t3 = [Fraction(1, 2)] * 3, [Fraction(1, 3)] * 3
print("controls (Y,N,N expected):", ctl(h, t3), ctl(t3, h), ctl(h, h))
print("key == keyB:", key == proto["keyB"], key)
print("table prompt rows identical to firstB rows:",
      [l for l in prompt.splitlines() if l[:2].isdigit()] == [l for l in proto["firstB"].splitlines() if l[:2].isdigit()])

# 3. answers
def parse(s):
    a = s.split()
    assert len(a) == N and set(a) <= {"Y", "N"}, s
    return a

gpt = {}
for r in resp:
    done = [a for a in r["attempts"] if a.get("round") == 2 and "completed" in a]
    assert len(done) == 1, (r["reader"], done)
    gpt["G%d" % r["reader"]] = parse(done[0]["completed"])
son = {}
for r in claude["readers"]:
    if r["status"] == "completed":
        son[r["reader"]] = parse(r["answer"])
print("readers: GPT", len(gpt), "Sonnet", len(son), "| non-completed:",
      [(r["reader"], r["status"]) for r in claude["readers"] if r["status"] != "completed"])

wrong = {n: [a[i] != key[i] for i in range(N)] for n, a in {**gpt, **son}.items()}
err = {n: sum(w) for n, w in wrong.items()}
G, S = list(gpt), list(son)
print("GPT errors per reader:", [err[n] for n in G], "total", sum(err[n] for n in G), "/", 16 * N)
print("Sonnet errors per reader:", {n: err[n] for n in S}, "total", sum(err[n] for n in S), "/", 9 * N)
for n in S:
    for i in range(N):
        if wrong[n][i]:
            print("  %s wrong on item %02d: key %s answered %s" % (n, i + 1, key[i], son[n][i]))
g_item = [sum(wrong[n][i] for n in G) for i in range(N)]
s_item = [sum(wrong[n][i] for n in S) for i in range(N)]
print("item | |exact diff| | GPT wrong | Sonnet wrong")
for i in range(N):
    if s_item[i] or g_item[i] >= 7:
        print("  %02d %.3e %d/16 %d/9" % (i + 1, abs(float(diff[i])), g_item[i], s_item[i]))
rest = [i for i in range(N) if s_item[i] == 0 and g_item[i] < 7]
print("  rest", len(rest), "items: GPT", sum(g_item[i] for i in rest), "/", 16 * len(rest),
      "Sonnet", sum(s_item[i] for i in rest), "/", 9 * len(rest))

# 4. pairwise co-errors vs uniform placement
def pairs(xs, ys=None):
    return list(combinations(xs, 2)) if ys is None else [(x, y) for x in xs for y in ys]

for name, ps in (("GPT-GPT", pairs(G)), ("GPT-Sonnet", pairs(G, S)), ("Sonnet-Sonnet", pairs(S))):
    co = sum(sum(wrong[a][i] and wrong[b][i] for i in range(N)) for a, b in ps)
    exp = sum(Fraction(err[a] * err[b], N) for a, b in ps)
    print("%s pairs %d co-errors %d/%d uniform expectation %.2f ratio %.2f" % (
        name, len(ps), co, len(ps) * N, float(exp), co / float(exp) if exp else float("nan")))
gtot = sum(g_item)
prop = sum(err[s] for s in S) * Fraction(sum(g * g for g in g_item), gtot)
print("GPT-Sonnet expectation if Sonnet errors fall in proportion to GPT item errors: %.2f" % float(prop))
lr = 1
for i in range(N):
    lr *= (Fraction(g_item[i], gtot) * N) ** s_item[i]
print("likelihood ratio proportional/uniform for the observed Sonnet error items: %.3f" % float(lr))
print("P(9 Sonnet all right on item 4 at GPT rate 10/16) = %.3e" % float((1 - Fraction(g_item[3], 16)) ** 9))
ns = sum(s_item)
print("P(no Sonnet error on item 4): uniform %.3f proportional %.3f" % (
    float((1 - Fraction(1, N)) ** ns), float((1 - Fraction(g_item[3], gtot)) ** ns)))

# 5. Pearson r and permutation test
def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / (sxx * syy) ** 0.5

r0 = pearson(g_item, s_item)
rng = random.Random(39555)
perm, hits, y = 100000, 0, list(s_item)
for _ in range(perm):
    rng.shuffle(y)
    if abs(pearson(g_item, y)) >= abs(r0) - 1e-12:
        hits += 1
print("Pearson r(GPT item errors, Sonnet item errors) = %.3f; permutation two-sided p = %.3f (%d perms, seed 39555)" % (
    r0, hits / perm, perm))

# 6. majority votes over all combinations
def maj_correct(members):
    c = 0
    for i in range(N):
        w = sum(wrong[m][i] for m in members)
        c += w * 2 < len(members)
    return c

print("individual mean correct: GPT %.2f Sonnet %.2f" % (
    sum(N - err[n] for n in G) / 16, sum(N - err[n] for n in S) / 9))
for k in (3, 5):
    for ng in range(k, -1, -1):
        tot = cnt = 0
        for gs in combinations(G, ng):
            for ss in combinations(S, k - ng):
                tot += maj_correct(gs + ss)
                cnt += 1
        print("k=%d %dG+%dS combos %d mean correct %.2f" % (k, ng, k - ng, cnt, tot / cnt))

worse = total = 0
for trio in combinations(G, 3):
    base = maj_correct(trio)
    for j in range(3):
        for s in S:
            total += 1
            worse += maj_correct(trio[:j] + trio[j + 1:] + (s,)) < base
print("k=3 single replacements GPT->Sonnet starting from all-GPT trios: worse %d / %d" % (worse, total))
ex = ("G1", "G2", "G14")
print("example G1,G2,G14 wrong items:", [i + 1 for i in range(N) if 2 * sum(wrong[m][i] for m in ex) > 3],
      "| G1,G2,S2:", [i + 1 for i in range(N) if 2 * sum(wrong[m][i] for m in ("G1", "G2", "S2")) > 3])

# 7. equal individual accuracy comparison
weak = [n for n in G if err[n] > 1]
g1 = [n for n in G if err[n] == 1]
s1 = [n for n in S if err[n] == 1]
for lab, third in (("GPT 1-error", g1), ("Sonnet 1-error", s1)):
    vals = [maj_correct(p + (t,)) for p in combinations(weak, 2) for t in third]
    print("weak pairs %d (from %d GPT readers with >1 error) + %s third (%d readers): mean %.3f over %d" % (
        len(list(combinations(weak, 2))), len(weak), lab, len(third), sum(vals) / len(vals), len(vals)))
