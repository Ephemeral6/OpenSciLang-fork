"""Compare the independent sweep (out_sweep.txt from perspective_check.py, model a only) with the
record's sweep.csv (case a_iso40) on common cells.
Usage: python compare_sweep.py out_sweep.txt sweep.csv"""
import csv
import sys
import numpy as np

mine = {}
for line in open(sys.argv[1]):
    p = line.split()
    if p and p[0] == "a" and "|" in line:
        s, d, M = int(p[1]), int(p[2]), float(p[3])
        vals = [float(x) for x in line.split("|", 1)[1].replace("|", " ").split()]
        mine[(s * 1000, d, M)] = vals  # A med,p90, PT med,p90, RD med,p90
rel, big = [], []
for r in csv.DictReader(open(sys.argv[2])):
    if r["case"] != "a_iso40":
        continue
    key = (int(float(r["s_au"])), int(float(r["d_pc"])), float(r["M_sun"]))
    if key not in mine:
        continue
    theirs = [float(r[c]) for c in ("D1_med", "D1_p90", "D2_med", "D2_p90", "D3_med", "D3_p90")]
    rel.append(np.array(mine[key]) / np.array(theirs) - 1)
    big.append(np.array(theirs) >= 0.01)  # out.txt has 4 decimals: small ratios are rounding-limited
rel, big = np.array(rel), np.array(big)
print(f"common cells: {len(rel)}")
for j, name in enumerate(["D1/A med", "D1/A p90", "D2/PT med", "D2/PT p90", "D3/RD med", "D3/RD p90"]):
    r = rel[big[:, j], j]
    print(f"  {name:10s} cells with ratio>=0.01: {len(r):3d}  mean rel diff {r.mean():+.4f}"
          f"  max |rel diff| {np.abs(r).max():.4f}  (all cells max {np.abs(rel[:, j]).max():.4f})")
