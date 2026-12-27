"""Compare the record's blind/Ixx.txt with my own blinded copies of the same records.

Usage: python -I faith.py THEIR_DIR THEIR_KEY MY_DIR MY_KEY
"""
import difflib, json, os, re, sys

tdir, tkey, mdir, mkey = sys.argv[1:5]
tk = {e["id"]: e["item"] for e in json.load(open(tkey, encoding="utf-8"))["key"]}
mk = {v: k for k, v in json.load(open(mkey, encoding="utf-8")).items()}


def norm(s):
    s = re.sub(r"\]\([^)]*\)", "]", s)
    s = re.sub(r"\[[^\]]*\]", "", s)
    s = re.sub(r"[\s`*#|>-]", "", s)
    return s


low = 1.0
for rid, mi in sorted(mk.items()):
    if rid.startswith("planted:"):
        continue
    ti = tk[rid]
    a = norm(open(os.path.join(tdir, ti + ".txt"), encoding="utf-8").read())
    b = norm(open(os.path.join(mdir, mi + ".txt"), encoding="utf-8").read())
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    r = sm.ratio()
    low = min(low, r)
    extra = [a[i1:i2] for op, i1, i2, j1, j2 in sm.get_opcodes() if op in ("replace", "insert", "delete") and i2 - i1 > 30]
    print("%-34s %s %s ratio=%.4f len %d/%d long-diffs=%d" % (rid, ti, mi, r, len(a), len(b), len(extra)))
    for e in extra[:2]:
        print("   their-only:", e[:120])
print("min ratio", round(low, 4))
