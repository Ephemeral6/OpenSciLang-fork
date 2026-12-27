"""Collect language aggregates from the search and bound runs. No personal data."""
import csv
from pathlib import Path
from statistics import mean
import sys


def read(d, f):
    with (d/f).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def write(d, f, rows):
    with (d/f).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect(d, dest):
    dest.mkdir(parents=True, exist_ok=False)
    trials = read(d,"near.csv")
    main = read(d,"allbound.csv")
    stars = [r for j in range(3) for r in read(d, f"strong{j}.csv")]
    by_id = {int(r["language"]): r for r in stars}
    assert len(by_id) == len(stars) == 79 and len(main) == 158
    rows = []
    for base in main:
        i, rule = int(base["language"]), base["rule"]
        star = by_id[i] if rule == "M1B" else None
        v = star if star and int(star["lower"]) > int(base["lower"]) else base
        method = "star" if v is star else "pair"
        options = [r for r in trials if int(r["language"]) == i and r["rule"] == rule]
        assert len(options) == 4
        t = min(options, key=lambda r: (int(r["final"]), int(r["seed"])))
        assert int(t["base"]) <= int(v["lower"]) <= int(t["final"]) <= int(t["observed"])
        assert (t["observed"], t["base"]) == (v["observed"], v["base"])
        assert int(v["lower"]) == 600*int(t["n"])-int(v["numerator"])//1000000
        rows.append(dict(language=i, name=t["name"], n=t["n"], rule=rule, base=t["base"],
                         observed=t["observed"], lower=v["lower"], upper=t["final"],
                         seed=t["seed"], changed=t["changed"], unmatched_rows=t["unmatched_rows"],
                         method=method, pair_lower=base["lower"], numerator=v["numerator"],
                         decisions=v["decisions"], agreements=v["agreements"],
                         inequalities=v["inequalities"]))
    write(dest, "bounds.csv", rows)
    write(dest, "trials.csv", trials)
    write(dest, "axes.csv", read(d,"axisbase.csv")+read(d,"direction.csv"))


def report(d):
    rows = read(d, "bounds.csv")
    for rule in ("S1B","M1B"):
        sub = [r for r in rows if r["rule"] == rule]
        pairs = []
        for r in sub:
            b, o, lo, hi = [int(r[k]) for k in ("base", "observed", "lower", "upper")]
            pairs.append(((o-hi)/(o-b), (o-lo)/(o-b), r["name"]))
        print(rule, len(pairs), "at least half, below half, unknown",
              sum(a >= .5 for a,b,n in pairs), sum(b < .5 for a,b,n in pairs),
              sum(a < .5 <= b for a,b,n in pairs))
        print("unweighted means", mean(p[0] for p in pairs), mean(p[1] for p in pairs))
        print("totals", {key:sum(int(r[key]) for r in sub) for key in
              ("base","observed","lower","upper","changed","unmatched_rows","decisions","agreements","inequalities")})
        print("extremes", sorted(pairs)[:2], sorted(pairs)[-3:])
        print("seed savings", [sum(int(r["observed"])-int(r["final"]) for r in read(d,"trials.csv")
                                  if r["rule"] == rule and int(r["seed"]) % 100 == j) for j in range(4)])
    axes = read(d, "axes.csv")
    for tag in sorted({v["rule"] for v in axes}):
        cases = [v for v in axes if v["rule"] == tag]
        assert len(cases) == 158
        saving = sum(max(int(v["observed"])-int(v["final"]) for v in cases if v["language"] == i)
                     for i in set(q["language"] for q in cases))
        print(tag, saving)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    if len(sys.argv)>2:
        collect(Path(sys.argv[2]), out)
    report(out)
