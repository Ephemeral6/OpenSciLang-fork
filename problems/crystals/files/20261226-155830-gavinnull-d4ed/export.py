"""Write the lowest endpoint of a given shell type as a crystal.py arrangement with exact fractions.

usage: python export.py SHELLS OUT.json FILE.jsonl [FILE.jsonl ...]
Cell entries (physical units, optimal scale) and fractional coordinates are rounded to multiples
of 1e-10; the file is then an explicit arrangement in its own right.
"""
import json
import sys
from fractions import Fraction as F

kind, out, files = sys.argv[1], sys.argv[2], sys.argv[3:]
best = None
for path in files:
    for line in open(path):
        r = json.loads(line)
        if r.get("kind") == kind and (best is None or r["energy"] < best["energy"]):
            best = r
q = lambda x: str(F(round(x * 10 ** 10), 10 ** 10))
json.dump({"cell": [[q(x) for x in v] for v in best["cell"]], "atoms": [[q(x % 1.0) for x in a] for a in best["frac"]]},
          open(out, "w"), indent=1)
print("seed index %d, n=%d, float energy %.12f, gradient %.1e, dmin %.6f -> %s"
      % (best["i"], best["n"], best["energy"], best["grad"], best["dmin_phys"], out))
