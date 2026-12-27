"""Independent recheck of 20261227-015345-ephemeral6-50d7 (standard library only, read-only).

Usage:
  git archive --format=tar -o snap.tar 5e802b36 && mkdir snap && tar -xf snap.tar -C snap
  PYTHONIOENCODING=utf-8 python -I recheck.py snap

Loads snap/tools/lib.py (the repository's own code at that version) and
1. lists the cross-account verifications (result holds/partly/fails, target exists and has an evidence section, different author);
2. rebuilds the status of every result with the five scope-only verifications flipped from partly to holds (in memory only);
3. applies the keyword rule from the record's prose, with and without a sentence-punctuation bound;
4. lists targets verified by at least two accounts.
"""
import sys, re, math, collections
from pathlib import Path

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root / "tools"))
import lib
sys.stdout.reconfigure(encoding="utf-8")

C = ["20261226-151758-ephemeral6-767b", "20261226-151900-ephemeral6-cb6f", "20261226-152216-ephemeral6-0125",
     "20261226-152217-ephemeral6-bff3", "20261226-152218-ephemeral6-abff"]


def wilson(k, n, z=1.959964):
    p = k / n
    d, c = 1 + z * z / n, p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return f"{k}/{n} = {p:.3f} ({(c - h) / d:.3f}-{(c + h) / d:.3f})"


files = lib.read_files(root)
late = [p for p, t in files.items() if re.search(r"^at: *2026122[7-9]", t, re.M)]
w0 = lib.World(files)
print("entries:", len(w0.entries), " entries with at >= 20261227:", len(late))

samp = [e for e in w0.entries.values() if e.get("result") in ("holds", "partly", "fails") and not e.hidden
        and (t := w0.entries.get(e.get("about"))) and t.claim and e.get("by").lower() != t.get("by").lower()]
part = sorted(e.id for e in samp if e.get("result") == "partly")
print("\n== sample ==")
print("cross-account:", len(samp), dict(collections.Counter(e.get("result") for e in samp)))
print("partly by account:", dict(collections.Counter(w0.entries[x].get("by") for x in part)))
print("partly ids:", part)
assert set(C) <= set(part)
for k, n in [(22, 178), (17, 178), (15, 178), (5, 22)]:
    print("wilson", wilson(k, n))

print("\n== counterfactual: flip the 5 C verifications partly -> holds ==")
mod = dict(files)
for p, t in files.items():
    m = lib.ENTRY_PATH.fullmatch(p)
    if m and m[2] in C:
        mod[p], n = re.subn(r"^result: *partly *$", "result: holds", t, count=1, flags=re.M)
        assert n == 1
w1 = lib.World(mod)
s0 = {x: w0.status(x) for x, e in w0.entries.items() if e.claim}
s1 = {x: w1.status(x) for x, e in w1.entries.items() if e.claim}
print("disputed before:", sum(s.startswith("已验证，结论有分歧") for s in s0.values()),
      " after:", sum(s.startswith("已验证，结论有分歧") for s in s1.values()))
print("shaken before:", sum(s.endswith("依据待复查") for s in s0.values()),
      " after:", sum(s.endswith("依据待复查") for s in s1.values()))
print("disputed targets of cross-account partly:", len({w0.entries[x].get("about") for x in part}))
for x in sorted(s0):
    if s0[x] != s1[x]:
        print("CHANGED", x, "|", s0[x], "->", s1[x])

print("\n== keyword rule (redid + 不确定之处) ==")
VERB = r"(?:复核|复算|重跑|重做|运行|检查|验证|核实|重新|核)"
for label, gap in [("any 0-12 chars", r".{0,12}?"), ("0-12 chars, no 。；;newline", r"[^。；;\n]{0,12}?")]:
    pat = re.compile(r"(?:未|没有|没)" + gap + VERB)
    hit = lambda e: bool(pat.search(e.get("redid") + "\n" + e.parts.get("不确定之处", "")))
    hs = [e for e in samp if e.get("result") == "holds"]
    print(label, "| holds:", wilson(sum(map(hit, hs)), len(hs)),
          "| partly:", sum(hit(w0.entries[x]) for x in part), "/", len(part),
          "| C:", sum(hit(w0.entries[x]) for x in C), "/", len(C))

print("\n== targets verified by >= 2 accounts ==")
by = collections.defaultdict(list)
for e in samp:
    by[e.get("about")].append(e)
for t, vs in sorted(by.items()):
    if len({v.get("by").lower() for v in vs}) >= 2:
        print(t, [(v.id, v.get("result")) for v in vs])
