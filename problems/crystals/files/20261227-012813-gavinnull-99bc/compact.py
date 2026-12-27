"""Compact the JSON-line outputs of ljsearch.py into two small tables (no coordinates):
runs.tsv      one row per random-start relaxation: N, seed, start, final energy, max gradient, function evaluations
polytypes.tsv one row per stacking: Hagg sequence, period, h-fraction, relaxed energy from the ideal start, best over all starts
usage: python compact.py OUTDIR FILES..."""
import json, sys
from collections import defaultdict
from pathlib import Path

out = Path(sys.argv[1])
runs, poly = [], defaultdict(dict)
for path in sys.argv[2:]:
    with open(path, encoding="utf-8-sig") as f:
        for l in f:
            if l.startswith("{"):
                d = json.loads(l)
                if d["tag"] == "random":
                    runs.append(d)
                else:
                    poly[d["seq"]][d["rep"]] = d["E"]
runs.sort(key=lambda d: (d["N"], d["seed"], d["start"]))
with open(out / "runs.tsv", "w", encoding="utf-8", newline="\n") as f:
    f.write("N\tseed\tstart\tE\tgmax\tnfev\n")
    for d in runs:
        f.write(f"{d['N']}\t{d['seed']}\t{d['start']}\t{d['E']:.12f}\t{d['gmax']:.1e}\t{d['nfev']}\n")
rows = []
for seq, reps in poly.items():
    L = len(seq)
    h = sum(seq[k] != seq[k - 1] for k in range(L)) / L
    rows.append((min(reps.values()), seq, L, h, reps[0], len(reps)))
rows.sort()
with open(out / "polytypes.tsv", "w", encoding="utf-8", newline="\n") as f:
    f.write("hagg\tperiod\th_fraction\tE_ideal_start\tE_best\tstarts\n")
    for eb, seq, L, h, e0, n in rows:
        f.write(f"{seq}\t{L}\t{h:.4f}\t{e0:.12f}\t{eb:.12f}\t{n}\n")
print(len(runs), "runs,", len(rows), "stackings")
