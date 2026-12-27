"""Assemble trials and report language-wise and pooled removals."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median
import sys


def read(p):
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def collect(out, root):
    support = {int(r["language"]): r for r in read(root/"support.csv")}
    out.mkdir(parents=True, exist_ok=False)
    trials = defaultdict(list)
    fields = ["language", "name", "m", "base", "observed", "mode", "seed", "rounds",
              "after1", "after5", "after10", "final"]
    with (out/"trials.csv").open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        for tag in ["Main", "Long", "Final", "Extra"]:
            for r in read(root/f"quota{tag}.csv"):
                trials[int(r["language"])].append(r)
                w.writerow(r)
    relaxed = defaultdict(list)
    for r in read(root/"quotaRelaxed.csv"):
        relaxed[int(r["language"])].append(r)
    assert len(trials) == 79 and len(relaxed) == 85
    for label, data in [("summary", trials), ("sensitivity", relaxed)]:
        with (out/f"{label}.csv").open("x", encoding="utf-8", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            head = ["language", "name", "m", "base", "observed", "seed", "rounds", "upper"]
            if label == "summary":
                head += ["affected_edges", "forced_extra", "prior_extra", "combined_lower"]
            else:
                head += ["run0", "run1", "run2"]
            w.writerow(head)
            for i, runs in data.items():
                assert len(runs) == (20 if label == "summary" else 3)
                best = min((r for r in runs if r["mode"] == "3"),
                           key=lambda r: (int(r["final"]), -int(r["rounds"]), int(r["seed"])))
                row = [best[t] for t in head[:7]]+[best["final"]]
                if label == "summary":
                    assert int(best["final"]) >= int(support[i]["combined_lower"])
                    row += [support[i][t] for t in head[8:]]
                else:
                    row += [r["final"] for r in runs]
                w.writerow(row)


def report(out):
    runs = read(out/"trials.csv")
    groups = defaultdict(list)
    for r in runs:
        groups[int(r["rounds"]), int(r["mode"]), int(r["seed"]) % 100].append(int(r["final"]))
    assert set(map(len, groups.values())) == {79}
    print("totals", sorted((key, sum(v)) for key, v in groups.items()))
    for label in ("summary", "sensitivity"):
        a = read(out/f"{label}.csv")
        data = []
        for x in a:
            b, o, u = [int(x[k]) for k in ("base", "observed", "upper")]
            data.append(((o-u)/(o-b), x["name"], o-u, o-b))
        vals = [x[0] for x in data]
        print(label, "base observed upper", [sum(int(r[k]) for r in a) for k in ("base", "observed", "upper")])
        print("mean median >=half >=0.75", mean(vals), median(vals),
              sum(t >= 0.5 for t in vals), sum(t >= 0.75 for t in vals))
        print(sorted(data)[:4], sorted(data)[-2:])
        if label == "summary":
            print("lower total", sum(int(r["combined_lower"]) for r in a))
            print("improved", [r for r in a if int(r["forced_extra"]) > int(r["prior_extra"])])
            print("initial best", sum(min(int(x["final"]) for x in runs if x["language"] == r["language"]
                                          and x["rounds"] == "30" and x["mode"] == "3") for r in a))


if __name__ == "__main__":
    destination = Path(sys.argv[1])
    if len(sys.argv) > 2:
        collect(destination, Path(sys.argv[2]))
    report(destination)
