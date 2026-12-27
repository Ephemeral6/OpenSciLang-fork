"""Collect the verifiable results of the runs, without publishing synthetic rows."""
import argparse
import csv
import json
from pathlib import Path

from grid import baseline, packing, survey
from lower import check, parse
from refine import runs
from upper import SWEEPS


def read(d, name):
    with (d/name).open(encoding="utf-8", newline="") as f:
        return {int(v["language"]): v for v in csv.DictReader(f)}


def save(d, name, header, content):
    with (d/name).open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(content)


def main(a):
    strict = read(a.initial, "upper.csv")
    relaxed = read(a.relaxed, "upper.csv")
    people = read(a.initial, "cohorts.csv")
    more = read(a.relaxed, "cohorts.csv")
    a.out.mkdir(parents=True, exist_ok=False)
    save(a.out, "cohorts.csv",
         ["language", "name", "speakers", "valid", "complete", "relaxed_valid", "relaxed_complete"],
         [[i, r["name"], r["speakers"], r["valid_responses"], r["complete"],
           more[i]["valid_responses"], more[i]["complete"]] for i, r in people.items()])
    trials, main_rows, extra_rows = [], [], []
    with (a.out/"prices.txt").open("x", encoding="ascii", newline="") as pf, \
            (a.out/"paths.jsonl").open("x", encoding="ascii", newline="") as jf:
        for i, _, _, m, h, o in survey(a.archive):
            if m < 10:
                continue
            start = strict[i]
            b = baseline(h)
            raw, pack, chosen = packing(h)
            assert [m, b, o, raw, pack] == [int(start[t]) for t in
                    ("m", "base", "observed", "sum_square_gaps", "packing")]
            price_text = (a.dual/f"{i:03d}.txt").read_text(encoding="ascii")
            pf.write(price_text)
            (idx, scale, prices), = parse(price_text)
            assert idx == i
            tri, states, numer, shift = check(h, scale, prices)
            best, solution = tri, None
            for d in a.extra:
                f = d/f"{i:03d}.json"
                if not f.exists():
                    continue
                data = json.loads(f.read_text(encoding="ascii"))
                assert data["language"] == i
                v = check(h, data["scale"], data["prices"], data["paths"])[0]
                assert data["lower"] == v
                if v > best:
                    best, solution = v, data
            if solution:
                jf.write(json.dumps(solution, separators=(",", ":"))+"\n")
            base_runs = [(int(start["upper"]), int(start["seed"]), SWEEPS, start["sha256"])]
            for j in range(6):
                trials.append([i, 100*i+j, SWEEPS, int(start[f"run{j}"])])
            later = [row for d in a.later for row in runs(d, i)]
            trials.extend([i, s, n, u] for u, s, n, digest in later)
            up, seed, steps, digest = min(base_runs+later)
            assert b+pack <= tri <= best <= up <= o
            main_rows.append([i, m, b, o, raw, pack, tri, best, up, seed, steps, digest, states,
                              scale, numer, shift, " ".join(map(str, chosen))])
    save(a.out, "trials.csv", ["language", "seed", "sweeps", "upper"], trials)
    save(a.out, "bounds.csv",
         ["language", "m", "base", "observed", "square_sum", "packing", "tri", "lower", "upper",
          "seed", "sweeps", "sha256", "states", "scale", "numerator", "correction", "faces"],
         main_rows)
    for i, r in relaxed.items():
        extra_rows.append([i, *(r[x] for x in ("m", "base", "observed", "packing", "upper",
                                               "seed", "sha256", "run0", "run1", "run2"))])
    save(a.out, "relaxed.csv",
         ["language", "m", "base", "observed", "packing", "upper", "seed", "sha256",
          "run0", "run1", "run2"], extra_rows)
    print("totals", [sum(col) for col in list(zip(*main_rows))[1:9]], "exact",
          sum(r[7] == r[8] for r in main_rows), "trials", len(trials))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in "archive initial relaxed dual out".split():
        p.add_argument(name, type=Path)
    p.add_argument("--later", type=Path, nargs="*", default=[])
    p.add_argument("--extra", type=Path, nargs="*", default=[])
    main(p.parse_args())
