"""Build sources.csv (9524 EDR3 sources: id, J2016.0 position, proper motion, G) from the in-repo sample.csv.
Usage: python -I mksources.py problems/wide-binaries/files/wide-orbit-feasibility/sample.csv sources.csv"""
import csv, sys

rows = list(csv.DictReader(open(sys.argv[1], newline="")))
w = csv.writer(open(sys.argv[2], "w", newline=""), lineterminator="\n")
w.writerow(["sid", "ra", "dec", "pmra", "pmdec", "G"])
seen = set()
for r in rows:
    for k in "12":
        s = r["source_id" + k]
        if s in seen:
            continue
        seen.add(s)
        w.writerow([s, r["ra" + k], r["dec" + k], r["pmra" + k], r["pmdec" + k], r["phot_g_mean_mag" + k]])
print(len(seen))
