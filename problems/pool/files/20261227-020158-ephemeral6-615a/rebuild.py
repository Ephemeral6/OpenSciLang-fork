"""Rebuild a multi-author archived file from source.json runs and check git blob hash."""
import hashlib, json, sys, os

root, rel, out = sys.argv[1], sys.argv[2], sys.argv[3]
files = os.path.join(root, "problems", "engineering", "files")
d = json.load(open(os.path.join(files, "engineering", "source.json"), encoding="utf-8"))
f = d["files"][rel]
commits = d["commits"]
parts = {a: open(os.path.join(files, p), "rb").read().splitlines(keepends=True) for a, p in f["parts"].items()}
pos = {a: 0 for a in parts}
buf = []
for sha, n in f["runs"]:
    a = commits[sha][0]
    buf += parts[a][pos[a]:pos[a] + n]
    pos[a] += n
data = b"".join(buf)
blob = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
print(rel, "bytes", len(data), "expected", f["bytes"], "blob", blob, "expected", f["git"], "OK" if blob == f["git"] else "MISMATCH")
print("leftover", {a: len(parts[a]) - pos[a] for a in parts})
open(out, "wb").write(data)
