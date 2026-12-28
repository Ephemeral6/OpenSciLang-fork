"""Independent rebuild of the 帚好/帚不 box table from OBIMD data.json (v16aaa8). Standard library only.
Usage: python -I v16_boxes.py data.json corpus.json boxes.tsv
Group k of a piece (chars sorted by OrderNumber) is paired with corpus line k of the same piece;
a pairing is accepted only if lengths agree. The Label->token map is then checked for consistency,
and every 帚 followed by 好/不 is taken from the aligned groups."""
import json, sys, collections

data = json.load(open(sys.argv[1], encoding="utf-8"))
corpus = dict((p, ls) for p, ls in json.load(open(sys.argv[2], encoding="utf-8")))
out = []
say = lambda *a: out.append(" ".join(str(x) for x in a))

lab2tok = collections.defaultdict(collections.Counter)
aligned, bad = [], []
for rec in data:
    p = rec["RubbingName"]
    groups = rec["RecordUtilSentenceGroupVoList"]
    ls = corpus.get(p)
    if ls is None or len(ls) != len(groups):
        bad.append((p, "group-count")); continue
    for k, (g, toks) in enumerate(zip(groups, ls)):
        cs = sorted(g["RecordUtilOracleCharVoList"], key=lambda c: c["OrderNumber"])
        if len(cs) != len(toks):
            bad.append((p, k + 1)); continue
        aligned.append((p, k + 1, cs, toks))
        for c, t in zip(cs, toks):
            lab2tok[c["Label"]][t] += 1
say("pieces in data:", len(data), "lines aligned:", len(aligned), "misaligned:", len(bad), bad[:10])
conflict = {l: c for l, c in lab2tok.items() if len(c) > 1}
say("distinct labels:", len(lab2tok), "labels mapped to >1 token:", len(conflict), list(conflict.items())[:8])
zhou_labels = {l: c for l, c in lab2tok.items() if "帚" in c}
say("labels that align with 帚:", {str(l): dict(c) for l, c in zhou_labels.items()})
# OrderNumber sanity: contiguous 0..n-1?
nc = sum(1 for _, _, cs, _ in aligned if [c["OrderNumber"] for c in cs] != list(range(len(cs))))
say("aligned lines whose OrderNumbers are not 0..n-1:", nc)

def cls(a, b):
    ax, ay, aw, ah = a; bx, by, bw, bh = b
    hov = min(ax + aw, bx + bw) > max(ax, bx)
    if hov and by >= ay + ah * 0.5: return "below-overlap"
    if hov and by + bh <= ay + ah * 0.5: return "above-overlap"
    if bx >= ax + aw and by < ay: return "upper-right"
    if bx + bw <= ax and by < ay: return "upper-left"
    return "other"

rows = []
for p, ln, cs, toks in aligned:
    for j in range(len(toks) - 1):
        if toks[j] == "帚" and toks[j + 1] in ("好", "不"):
            a = tuple(int(v) for v in cs[j]["Position"].split(","))
            b = tuple(int(v) for v in cs[j + 1]["Position"].split(","))
            rows.append((p, ln, j + 1, "帚" + toks[j + 1], a, b, cls(a, b)))
say("rebuilt rows:", len(rows), collections.Counter(r[3] for r in rows))

ref = []
with open(sys.argv[3], encoding="utf-8") as f:
    head = f.readline()
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) < 7: continue
        ref.append((c[0], int(c[1]), int(c[2]), c[3], tuple(map(int, c[4].split(","))), tuple(map(int, c[5].split(","))), c[6]))
say("boxes.tsv rows:", len(ref), collections.Counter(r[3] for r in ref))
mine = {r[:4]: r for r in rows}
theirs = {r[:4]: r for r in ref}
say("keys only in mine:", sorted(set(mine) - set(theirs)))
say("keys only in boxes.tsv:", sorted(set(theirs) - set(mine)))
diff = [k for k in set(mine) & set(theirs) if mine[k][4:6] != theirs[k][4:6]]
say("rows with different coordinates:", len(diff), diff)
say("boxes.tsv category counts (帚好):", collections.Counter(r[6] for r in ref if r[3] == "帚好"))
say("my category counts (帚好):", collections.Counter(r[6] for r in rows if r[3] == "帚好"))
say("my vs their category cross-tab:", collections.Counter((mine[k][6], theirs[k][6]) for k in set(mine) & set(theirs)))
for r in rows:
    if r[0] in ("H7007", "H2835", "H2642", "H17380") or r[3] == "帚不":
        say("row", r)
print("\n".join(out))
