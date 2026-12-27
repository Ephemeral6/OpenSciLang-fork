"""Summarise quench.py outputs: per structure and temperature, how many snapshots return to the starting minimum
(|Eq - E0| < 0.01 kJ/mol), the range of Eq - E0, and the ice core of the quenched structures.
usage: python qsummary.py QUENCHDIR"""
import glob, os, re, sys
from collections import defaultdict

rows = defaultdict(list)
for path in glob.glob(os.path.join(sys.argv[1], "*.txt")):
    m = re.match(r"(.+)-T(\d+)-s(\d+)\.txt$", os.path.basename(path))
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        w = line.split()
        d = dict(zip(w[2::2], w[3::2]))
        rows[m.group(1), int(m.group(2))].append((float(d["Eq-E0"]), int(d["core"]), int(d["bonds"]), "INVALID" in line))
print("structure T n_snap same_min min(Eq-E0) max(Eq-E0) lower_than_start cores(min-max) invalid")
for (s, T) in sorted(rows):
    r = rows[s, T]
    same = sum(abs(x[0]) < 0.01 for x in r)
    lower = sum(x[0] < -0.01 for x in r)
    cores = [x[1] for x in r]
    print(f"{s} {T} {len(r)} {same} {min(x[0] for x in r):+.3f} {max(x[0] for x in r):+.3f} {lower} {min(cores)}-{max(cores)} {sum(x[3] for x in r)}")
