"""Collect my runs into decisions.csv (one row per pair) and print a summary.
usage: python -I summarize.py results.csv decisions.csv"""
import csv
import json
import sys
from collections import Counter

res_csv, out_csv = sys.argv[1:3]
theirs = {int(r["row1"]): r for r in csv.DictReader(open(res_csv, newline=""))}
tags = [("r3", "r3"), ("r3plus", "r3plus"), ("r5", "r5"), ("main", "main"), ("r8", "r8"), ("r8plus", "r8plus"), ("free", "free")]
runs = {}
for t, col in tags:
    o = json.load(open("out_%s.json" % t))
    runs[t] = {r["row"]: r for r in o["results"]}
    c = Counter(r["status"] for r in o["results"])
    nb = Counter(theirs[r["row"]]["bin_au"] for r in o["results"] if r["status"] == "N")
    same = sum((r["status"] == "N") == (theirs[r["row"]][col] == "N") for r in o["results"])
    print("%-7s R=%s lam=%s V=%s  status=%s  N by bin 250/500/1000: %d/%d/%d  agree with record: %d/4762" % (
        t, o["R"], o["lam"], o["V"], dict(c), nb["250-500"], nb["500-1000"], nb["1000-1500"], same))
with open(out_csv, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["row1", "bin_au"] + [t for t, _ in tags] + ["main_L", "main_r_au", "main_witness_hex_p1_p2_pmra1_pmdec1_pmra2_pmdec2_f1_f2"])
    for row in sorted(runs["main"]):
        m = runs["main"][row]
        st = ["Y" if runs[t][row]["status"] == "W" else runs[t][row]["status"] for t, _ in tags]
        w.writerow([row, theirs[row]["bin_au"]] + st + (
            ["%.6g" % m["L"], "%.1f" % m["r"], " ".join(m["pt"])] if m["status"] == "W" else ["", "", ""]))
for name in ("ctl_rot", "ctl_soundW", "ctl_brokenW"):
    o = json.load(open(name + ".json"))
    c = Counter(r["status"] for r in o["results"])
    print(name, dict(c), "N rows:", [r["row"] for r in o["results"] if r["status"] == "N"])
print("lamscan:")
for r in json.load(open("lamscan.json")):
    print(r)
