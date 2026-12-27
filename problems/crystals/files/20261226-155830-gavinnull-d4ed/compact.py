"""Write all search records as one compact CSV (gzip): n, seed index, status, energy, gradient norm, shells.

usage: python compact.py OUT.csv.gz FILE.jsonl [FILE.jsonl ...]
"""
import gzip
import json
import sys

rows = []
for f in sys.argv[2:]:
    for line in open(f):
        r = json.loads(line)
        status = "failed:" + r["error"].split("(")[0] if "error" in r else "ok"
        rows.append((r["n"], r["i"], status, r.get("energy"), r.get("grad"), r.get("kind", "")))
rows.sort(key=lambda t: (t[0], t[1]))
with gzip.open(sys.argv[1], "wt") as out:
    out.write("n,i,status,energy,grad,shells\n")
    for n, i, s, e, g, k in rows:
        out.write("%d,%d,%s,%s,%s,%s\n" % (n, i, s, "" if e is None else "%.13f" % e, "" if g is None else "%.2e" % g, k))
print(len(rows), "rows")
