"""Independent blinding of the 22 cross-account 'partly' verifications coded in 50d7.

Usage: python -I blind2.py REPO CODES_JSON EXTRA_DIR OUT_DIR KEY_JSON
Reads only the repository; writes OUT_DIR/Mxx.txt and KEY_JSON.
"""
import glob, json, os, random, re, sys

repo, codes_path, extra_dir, out_dir, key_path = sys.argv[1:6]
ids = [p["id"] for p in json.load(open(codes_path, encoding="utf-8"))["partly"]]
assert len(ids) == 22

entries = {}
names = set()
for f in glob.glob(os.path.join(repo, "problems", "*", "entries", "*.md")):
    rid = os.path.basename(f)[:-3]
    entries[rid] = f
    head = open(f, encoding="utf-8").read().split("\n---", 1)[0]
    for k in ("by", "moved_by"):
        m = re.search(r"^" + k + r":\s*(.+)$", head, re.M)
        if m:
            names.add(m.group(1).strip())
for f in glob.glob(os.path.join(repo, "people", "*.md")):
    names.add(os.path.basename(f).split(".")[0])

ID_RE = re.compile(r"\d{8}-\d{6}-[A-Za-z0-9_-]+?-[0-9a-f]{4}")
LINK_RE = re.compile(r"\]\(([^)]*)\)")
slug_ids = sorted((r for r in entries if not ID_RE.fullmatch(r) and len(r) >= 6), key=len, reverse=True)


def blind(text):
    text = LINK_RE.sub("]([链接])", text)
    text = ID_RE.sub("[记录编号]", text)
    for s in slug_ids:
        text = re.sub(r"(?<![A-Za-z0-9-])" + re.escape(s) + r"(?![A-Za-z0-9-])", "[记录编号]", text)
    for n in sorted(names, key=len, reverse=True):
        pat = r"(?<![A-Za-z0-9])" + re.escape(n) + r"(?![A-Za-z0-9])"
        if n.lower() == "claude":
            # keep model names such as "Claude Opus 5.5"
            pat += r"(?!\s*(?:Opus|Sonnet|Haiku|Fable|Code|\d))"
        text = re.sub(pat, "[账号]", text, flags=re.I)
    return text


def material(path):
    raw = open(path, encoding="utf-8").read()
    _, head, body = raw.split("---", 2)
    m = re.search(r"^redid:\s*(.*)$", head, re.M)
    redid = m.group(1).strip() if m else "（无）"
    return blind("redid: " + redid + "\n\n" + body.strip() + "\n")


items = [(rid, entries[rid]) for rid in ids]
for f in sorted(glob.glob(os.path.join(extra_dir, "*.md"))):
    items.append(("planted:" + os.path.basename(f)[:-3], f))

random.Random(77413).shuffle(items)
os.makedirs(out_dir, exist_ok=True)
key = {}
for i, (rid, path) in enumerate(items, 1):
    txt = material(path)
    for n in names:
        if n.lower() == "claude":
            leak = re.search(r"(?<![A-Za-z0-9])claude(?![A-Za-z0-9])(?!\s*(?:Opus|Sonnet|Haiku|Fable|Code|\d))", txt, re.I)
        else:
            leak = re.search(r"(?<![A-Za-z0-9])" + re.escape(n) + r"(?![A-Za-z0-9])", txt, re.I)
        if leak:
            sys.exit("leak of %s in %s" % (n, rid))
    if ID_RE.search(txt):
        sys.exit("id leak in " + rid)
    open(os.path.join(out_dir, "M%02d.txt" % i), "w", encoding="utf-8", newline="\n").write(txt)
    key["M%02d" % i] = rid
json.dump(key, open(key_path, "w", encoding="utf-8", newline="\n"), ensure_ascii=False, indent=1)
print(len(items), "items;", len(names), "account names")
