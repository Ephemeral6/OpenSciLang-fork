"""Summarise balanced-vs-control differences across redraw seeds. Usage: python3 summ.py out.json [out2.json ...]"""
import json, statistics, sys

seeds = {}
for f in sys.argv[1:]:
    seeds.update(json.load(open(f, encoding="utf-8"))["balanced"])
print("seeds:", len(seeds))
cells = list(next(iter(seeds.values()))["cells"])
for key in cells + ["TOTAL"]:
    vals, ns = [], []
    for s in seeds.values():
        c = s["total"] if key == "TOTAL" else s["cells"][key]
        if c["n"]:
            vals.append(100 * (c["bal"] - c["ctrl"]) / c["n"])
            ns.append(c["n"])
    if vals:
        print(f"{key}: n {min(ns)}-{max(ns)}  diff mean {statistics.mean(vals):.2f}  sd {statistics.stdev(vals):.2f}  "
              f"min {min(vals):.2f}  max {max(vals):.2f}")
