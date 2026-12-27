"""Group search endpoints by energy (rounded to 1e-9) and per-atom shell types.

usage: python summary.py FIRST LAST FILE.jsonl [FILE.jsonl ...]   (expected seed indices FIRST <= i < LAST)
Shell letters: c = cuboctahedral 12-neighbour shell, h = anticuboctahedral, x<k> = k neighbours
within 1.2 times the shortest distance, a<k> = 12 neighbours with k antipodal pairs.
"""
import collections
import json
import sys

E_HCP = -8.6110704593713856
first, last = int(sys.argv[1]), int(sys.argv[2])
rows, errors, seen = [], [], collections.Counter()
for path in sys.argv[3:]:
    for line in open(path):
        r = json.loads(line)
        seen[r["i"]] += 1
        (errors if "error" in r else rows).append(r)
missing = [i for i in range(first, last) if seen[i] == 0]
dup = [i for i, c in seen.items() if c > 1]
print("n=%d seeds %d..%d: records %d, missing %d, duplicated %d" % (rows[0]["n"], first, last - 1, sum(seen.values()), len(missing), len(dup)))
print("returned endpoints %d; failed runs %d (%s)" % (len(rows), len(errors),
      ", ".join("%s: %d" % kv for kv in collections.Counter(e["error"].split("(")[0] for e in errors).items())))
rows.sort(key=lambda r: r["energy"])
print("lowest energy %.12f; HCP %.12f; lowest - HCP = %.3e" % (rows[0]["energy"], E_HCP, rows[0]["energy"] - E_HCP))
print("largest gradient norm among endpoints with E < -8.6: %.1e" % max(r["grad"] for r in rows if r["energy"] < -8.6))
groups = collections.OrderedDict()
for r in rows:
    groups.setdefault(("%.9f" % r["energy"], r["kind"]), []).append(r)
print("%-14s %-16s %6s %6s %6s %8s  lowest index" % ("energy", "shells", "count", "even", "odd", "dmin"))
for (e, kind), rs in groups.items():
    if float(e) < -8.6 or len(rs) >= 20:
        print("%-14s %-16s %6d %6d %6d %8.5f  %d" % (e, kind, len(rs), sum(r["i"] % 2 == 0 for r in rs),
                                                 sum(r["i"] % 2 for r in rs), rs[0]["dmin_phys"], rs[0]["i"]))
other = [r for r in rows if "x" in r["kind"] or "a" in r["kind"]]
if other:
    print("lowest endpoint that is not 12-coordinated close packing: %.9f (%s, index %d)" % (other[0]["energy"], other[0]["kind"], other[0]["i"]))
print("endpoints with E > -8: %d; distinct (energy, shells) groups: %d" % (sum(r["energy"] > -8 for r in rows), len(groups)))
