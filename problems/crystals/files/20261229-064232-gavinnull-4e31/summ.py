"""Summarise search.py output: random starts (runs/k*_s*.jsonl) and basin
hopping (runs/hop_k*_s*.jsonl).  Prints, per k, the number of local optima,
the best value, how often the best basin (to 1e-7) was reached, the number of
active pairs at the best optimum, and the most frequent basins (to 1e-6)."""
import json, glob
from collections import Counter


def load(pat):
    L = []
    for f in sorted(glob.glob(pat)):
        for line in open(f):
            try:
                L.append(json.loads(line))
            except Exception:
                pass
    return L


for k in range(6):
    for tag, pat in (("random", "runs/k%d_s*.jsonl" % k), ("hopping", "runs/hop_k%d_s*.jsonl" % k)):
        L = load(pat)
        if not L:
            continue
        L.sort(key=lambda d: -d["m"])
        b = L[0]
        hits = sum(1 for d in L if abs(d["m"] - b["m"]) < 1e-7)
        cen = Counter(round(d["m"], 6) for d in L if d["m"] > 0.5)
        print("k=%d %-7s optima=%5d best=%.10f hits=%4d active=%d deg=(%d,%d) common=%d minAy=%.4f"
              % (k, tag, len(L), b["m"], hits, b["active"], b["deg_x"], b["deg_y"], b["common"],
                 b["min_A_to_y"] if b["min_A_to_y"] else -1))
        print("        top basins:", cen.most_common(5) if tag == "random" else
              sorted(cen.items(), reverse=True)[:3])
