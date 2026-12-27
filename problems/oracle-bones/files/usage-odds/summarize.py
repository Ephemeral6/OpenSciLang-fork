#!/usr/bin/env python3
"""Read anonymous counts only. No model, generator or corpus import. CC BY 4.0."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REPS = 5000
CASES = ("all", "clean60", "clean40", "single_mask", "exact_positive",
         "similar_positive", "six_new", "all_new", "mixed", "all_seen", "pair_old", "pair_new",
         "budget", "parity", "even", "odd", "keep1", "keep2", "keep4")


def get(table):
    return {k: sum(col) for k, col in zip(table["keys"], zip(*table["clusters"]))}


def check(name, cell):
    rows = cell["strata"]
    total = get(rows["all"])
    n = total["n"]
    assert n == (1200 if name == "old" else 600)
    assert 0 < len(rows["all"]["clusters"]) <= cell["pool"]
    for table in rows.values():
        assert table["keys"][:5] == ["n", "base", "main", "gain", "loss"]
        for num, base, main, plus, minus, *others in table["clusters"]:
            assert main-base == plus-minus and plus <= main and minus <= base
            assert base+plus <= num and min(num, base, main, plus, minus, *others) >= 0
            assert all(v <= num for v in others)
    for group, parts in (("all", ("all_new", "all_seen", "mixed")),
                         ("all", ("pair_old", "pair_new")),
                         ("parity", ("even", "odd")), ("parity", ("keep1", "keep2", "keep4"))):
        if any(s in rows for s in parts):
            for key in ("n", "base", "main", "gain", "loss"):
                assert sum(get(rows[s])[key] for s in parts if s in rows) == get(rows[group])[key]
    if name == "old":
        assert len(cell["papers"]) == 20
        for key in ("n", "base", "main"):
            assert sum(p[key] for p in cell["papers"]) == total[key]
    else:
        assert get(rows["clean60"]) == {k: total[k] for k in rows["clean60"]["keys"]}


def stats(cells, group="all", a="main", b="base"):
    """Resample whole targets within each cell. Keep cell weights fixed."""
    rng = np.random.default_rng(20261226)
    samples = np.zeros(REPS)
    count = Counter()
    units = 0
    positive = negative = 0
    for cell in cells:
        if group not in cell["strata"]:
            continue
        table = cell["strata"][group]
        agg = get(table)
        count.update(agg)
        data = np.array(table["clusters"], dtype=int)
        keys = table["keys"]
        delta = data[:, keys.index(a)] - data[:, keys.index(b)]
        n = data[:, 0]
        units += len(n)
        positive += int((delta > 0).sum())
        negative += int((delta < 0).sum())
        for j in range(0, REPS, 250):
            select = rng.integers(len(n), size=(min(250, REPS-j), len(n)))
            samples[j:j+len(select)] += n.sum()*delta[select].sum(1)/n[select].sum(1)
    if not count["n"]:
        return None
    lo, hi = np.quantile(samples*100/count["n"], [.025, .975]).tolist()
    return dict(count, targets=units, positive=positive, negative=negative,
                pp=100*(count[a]-count[b])/count["n"], lo=lo, hi=hi)


def describe(cells, detail):
    vals, sums = Counter(), Counter()
    for c in cells:
        vals.update(c["totals"])
        sums.update(c["sums"])
    ans = {"groups": {}, "diagnostics": {}}
    for g in CASES if detail else ("all", "budget", "parity", "six_new", "all_new", "pair_new"):
        result = stats(cells, g)
        if result:
            ans["groups"][g] = result
    if detail:
        for b in ("anonymous", "tokens", "profiles", "mismatch", "near"):
            ans["diagnostics"]["main-"+b] = stats(cells, "all", "main", b)
        if "parity" in ans["groups"]:
            ans["diagnostics"]["cross-same"] = stats(cells, "parity", "main", "same")
    n = ans["groups"]["all"]["n"]
    ans["measurements"] = dict(vals, **sums)
    ans["nll"] = sums["nll"]/n
    ans["pmax"] = sums["confidence"]/n
    if vals["high_n"]:
        ans["high_accuracy"] = vals["high_right"]/vals["high_n"]
        ans["high_confidence"] = sums["high_mass"]/vals["high_n"]
    return ans


def report(records):
    res = {}
    for number, items in records.items():
        assert set(items) == {"old", "D1", "D2", "D4", "D8", "U1", "U2", "U4", "U8"}
        for name, cell in items.items():
            check(name, cell)
        by = {name: describe([cell], name == "old") for name, cell in items.items()}
        for label in ("D", "U", "modern"):
            by[label] = describe([v for k, v in items.items() if k != "old"
                                  and (label == "modern" or k[0] == label)], True)
        res[number] = by
    return res


def display(results):
    for number, tables in results.items():
        print("set", number, "    n  base full gain loss   pp   cluster 95%   NLL   "
              "anonymous tokens profiles mismatch near far left right blank reverse regroup")
        for name, row in tables.items():
            a = row["groups"]["all"]
            print(f"{name:6s}", *(a[k] for k in ("n", "base", "main", "gain", "loss")),
                  f"{a['pp']:+.2f} [{a['lo']:+.2f},{a['hi']:+.2f}] {row['nll']:.4f}",
                  *(a[k] for k in ("anonymous", "tokens", "profiles", "mismatch", "near",
                                   "far", "left", "right", "blank", "reverse", "regroup")))
        for name in ("modern", "old"):
            print(name, "subsets. budget: far vs near. parity/keep/even/odd: baseline vs cross-fit.")
            for key, a in tables[name]["groups"].items():
                print(f" {key:17s}", *(a[k] for k in ("n", "base", "main", "gain", "loss")),
                      f"{a['pp']:+.2f} [{a['lo']:+.2f},{a['hi']:+.2f}]",
                      "same="+str(a["same"]) if "same" in a else "")


def main():
    args = sys.argv[1:]
    as_json = "--json" in args
    if as_json:
        args.remove("--json")
    if args:
        if len(args) != 2 or args[0] != "--dev":
            raise SystemExit("summarize.py [--json] [--dev path/to/set1.json]")
        records = {"1": json.loads(Path(args[1]).read_text(encoding="utf-8"))}
    else:
        data = json.loads((HERE/"results.json").read_text(encoding="utf-8"))
        assert data["frozen"] == hashlib.sha256((HERE/"frozen.json").read_bytes()).hexdigest()
        records = data["sets"]
    output = report(records)
    if as_json:
        print(json.dumps(output, ensure_ascii=False, allow_nan=False, indent=1))
    else:
        display(output)


if __name__ == "__main__":
    main()
