"""Ratios for prespecified full-cohort totals and descriptive sensitivity checks."""
from collections import Counter
import csv
from fractions import Fraction as F
from pathlib import Path
import sys


def read(path):
    with path.open(encoding="utf-8") as f:
        return {int(r["language"]): r for r in csv.DictReader(f)}


def main(d):
    people = read(d/"cohorts.csv")
    raw = read(d/"bounds.csv")
    terms = ["m", "base", "observed", "packing", "tri", "lower", "upper"]
    data = {i: tuple(int(x[key]) for key in terms) for i, x in raw.items()}

    def ratio(row):
        m, b, o, pack, tri, lo, hi = row
        return F(lo-b, o-b), F(hi-b, o-b)

    def pool(ids):
        totals = tuple(map(sum, zip(*(data[i] for i in ids))))
        return totals, tuple(float(t) for t in ratio(totals))

    all_ids = set(data)
    for name, ids in [("all", all_ids),
                      ("all complete", {i for i in data if data[i][0] == int(people[i]["speakers"])}),
                      ("at least 80 percent", {i for i in data if data[i][0]*5 >= 4*int(people[i]["speakers"])}),
                      ("at least 20 complete", {i for i in data if data[i][0] >= 20})]:
        print(name, len(ids), pool(ids))
    omit = {i: pool(all_ids-{i})[1] for i in data}
    for p in (0, 1):
        print("leave one out", min((v[p], i) for i, v in omit.items()),
              max((v[p], i) for i, v in omit.items()))
    vals = sorted((ratio(r), people[i]["name"], i) for i, r in data.items())
    print("extreme low/high", vals[:2], vals[-2:])
    print("score spread", Counter(row[-1]-row[-2] for row in data.values()))
    print("tri exact", sum(x[4] == x[-1] for x in data.values()),
          "tri improved", sum(x[4] < x[-2] for x in data.values()))
    print("unresolved", sorted((r[-1]-r[-2], people[i]["name"]) for i, r in data.items())[-6:])
    print("sweeps", Counter(int(row["sweeps"]) for row in raw.values()))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
