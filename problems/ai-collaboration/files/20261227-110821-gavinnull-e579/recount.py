"""Independent recount of cross-account verifications at a fixed git revision.

Usage (repository root):  python -I recount.py . 883b5ec1
Reads problems/*/entries/*.md and the moved records' original.json via git;
standard library only, writes nothing.
"""
import collections
import json
import math
import re
import statistics
import subprocess
import sys

repo, rev = sys.argv[1], sys.argv[2]


def git(*a, inp=None):
    return subprocess.run(["git", "-C", repo, *a], input=inp,
                          capture_output=True, check=True).stdout


names = [n for n in git("ls-tree", "-r", "--name-only", rev, "problems").decode().splitlines()
         if re.fullmatch(r"problems/[^/]+/entries/[^/]+\.md", n)]
out = git("cat-file", "--batch", inp="".join(f"{rev}:{n}\n" for n in names).encode())
recs, pos = {}, 0
for n in names:
    nl = out.index(b"\n", pos)
    size = int(out[pos:nl].split()[2])
    body = out[nl + 1:nl + 1 + size].decode("utf-8")
    pos = nl + 2 + size
    h = {}
    m = re.match(r"---\n(.*?)\n---\n", body, re.S)
    for line in (m.group(1).splitlines() if m else []):
        mm = re.match(r"([A-Za-z_]+):\s?(.*)$", line)
        if mm:
            h[mm.group(1)] = mm.group(2).strip()
    h["_topic"], h["_body"] = n.split("/")[1], body
    recs[n.rsplit("/", 1)[1][:-3]] = h

about = {k: v for k, v in recs.items() if v.get("about")}
print("entries", len(recs), "| with about", len(about),
      dict(collections.Counter(v.get("result") for v in about.values())))
sample = []
for k, v in sorted(about.items()):
    if v.get("result") not in ("holds", "partly", "fails"):
        continue
    t = recs.get(v["about"])
    if t is None:
        print("missing target", k)
    elif v.get("by") == t.get("by") or (v.get("by_id") and v.get("by_id") == t.get("by_id")):
        print("same account:", k, v.get("by"), v["result"])
    else:
        sample.append(k)
R = lambda k: recs[k]["result"]
T = lambda k: recs[recs[k]["about"]]
print("cross-account", len(sample), dict(collections.Counter(map(R, sample))))
print("verifier = mover of target:",
      sum(recs[k].get("by") == T(k).get("moved_by") for k in sample))


def wilson(x, n, z=1.959964):
    p, d = x / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return f"{max(c - h, 0):.2f}-{c + h:.2f}"


def group(label, f):
    g = collections.defaultdict(lambda: [0, 0])
    for k in sample:
        g[f(k)][1] += 1
        g[f(k)][0] += R(k) != "holds"
    print("--", label)
    for kk, (x, n) in sorted(g.items(), key=lambda t: (-t[1][1], str(t[0]))):
        print(f"   {kk}: {x}/{n} ({wilson(x, n)})")


def fam(ai):
    if ai is None or "原记录" in ai or "迁入" in ai or "未注明" in ai:
        return "unattributed"
    a = ai.lower()
    f = [s for s, keys in (("Claude", ("claude",)), ("GPT", ("gpt", "codex")),
                           ("DeepSeek", ("deepseek",))) if any(x in a for x in keys)]
    return "+".join(f) or "other"


LIT = {"pool", "paper-check", "oracle-bones", "engineering"}


def rtype(h):
    m = re.search(r"^# (.+)$", h["_body"], re.M)
    title = m.group(1) if m else ""
    if h["_topic"] in LIT or h.get("paper"):
        return "literature"
    if "证明" in title or "certificate" in title.lower() or h["_body"].count("证明") >= 3:
        return "proof"
    return "numeric"


group("target topic", lambda k: T(k)["_topic"])
group("target author", lambda k: T(k).get("by"))
group("target moved", lambda k: bool(T(k).get("moved_by")))
group("target kind", lambda k: T(k).get("kind"))
group("target model family", lambda k: fam(T(k).get("ai")))
group("target type (keyword rule)", lambda k: rtype(T(k)))
group("verifier / family", lambda k: (recs[k].get("by"), fam(recs[k].get("ai"))))
group("verifier decided", lambda k: recs[k].get("decided"))
group("verifier is mover", lambda k: recs[k].get("by") == T(k).get("moved_by"))


def rel(k, mixed_same):
    tf, vf = fam(T(k).get("ai")), fam(recs[k].get("ai"))
    if tf == "unattributed":
        return "unattributed"
    if "+" in tf:
        return "same" if mixed_same else "different"
    return "same" if tf == vf else "different"


group("same/different family (mixed target counted as different)", lambda k: rel(k, False))
group("same/different family (mixed target counted as same)", lambda k: rel(k, True))

print("partly/fails:")
for k in sample:
    if R(k) != "holds":
        print("  ", k, recs[k].get("by"), "->", recs[k]["about"], T(k).get("by"), T(k)["_topic"])
multi = collections.Counter(recs[k]["about"] for k in sample)
print("targets", len(multi), "| with >=2 cross-account verifications:")
for a, c in multi.items():
    if c >= 2:
        print("  ", a, [(k, recs[k].get("by"), R(k)) for k in sample if recs[k]["about"] == a])

DOI = re.compile(r"10\.\d{4,9}/[^\s)\]>|,;\"'，。；、）]+")
verified = set(multi)
by_doi = collections.defaultdict(list)
for rid, h in recs.items():
    if h.get("about"):
        continue
    m = DOI.search(h.get("paper", "")) or (None if h.get("moved_by") else DOI.search(h["_body"]))
    if m:
        by_doi[m.group(0).rstrip(".").lower()].append(rid)
print("DOI groups", len(by_doi), "| >=2 records", sum(len(v) > 1 for v in by_doi.values()))
for d, v in sorted(by_doi.items()):
    if len(v) > 1 and verified & set(v):
        print("  ", d, [(r, "verified" if r in verified else "-") for r in v])
keyed = {r for v in by_doi.values() for r in v}
nokey = sorted(r for r in verified if not recs[r].get("about") and r not in keyed)
print("verified non-verification records without DOI key", len(nokey), nokey)
by_text = collections.defaultdict(list)
for rid, h in recs.items():
    if not h.get("about") and h.get("paper") and not DOI.search(h["paper"]):
        by_text[h["paper"]].append(rid)
rep = [v for v in by_text.values() if len(v) > 1]
print("DOI-free paper texts: repeated groups", len(rep),
      "| containing a verified record", sum(bool(verified & set(v)) for v in rep))
for v in rep:
    if verified & set(v):
        print("  ", [(r, "verified" if r in verified else "-") for r in v])

lens = collections.defaultdict(list)
for k in sample:
    t = T(k)
    if not t.get("moved_by"):
        continue
    try:
        raw = git("show", f"{rev}:problems/{t['_topic']}/files/{recs[k]['about']}/original.json")
    except subprocess.CalledProcessError:
        print("no original.json:", recs[k]["about"])
        continue
    art = json.loads(raw.decode("utf-8")).get("draft", {}).get("artifact", "")
    lens[(R(k), "Feynman724" if t.get("by") == "Feynman724" else "others")].append(len(art))
print("draft.artifact length: n, median, upper-middle element, range")
for key, v in sorted(lens.items()):
    v.sort()
    print("  ", key, len(v), statistics.median(v), v[len(v) // 2], v[0], v[-1])
