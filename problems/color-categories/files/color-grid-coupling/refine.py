"""Try longer runs where the initial construction does not meet the certified bound."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path

from grid import EDGES, survey
from lower import check, parse
from upper import solve


def trial(binary, i, h, low, out, first, count, sweeps):
    rows = []
    for r in range(first, first+count):
        seed = 100*i+r
        u, checksum, _ = solve(binary, h, EDGES, seed, sweeps)
        assert u >= low
        rows.append((i, seed, sweeps, u, checksum))
        if u == low:
            break
    if rows:
        with out.open("x", encoding="ascii", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(rows)
        print(i, min(row[3] for row in rows)-low, len(rows), flush=True)


def runs(d, i):
    f = d/f"{i:03d}.csv"
    if not f.exists():
        return []
    with f.open(encoding="ascii", newline="") as s:
        return [(int(u), int(seed), int(sweeps), digest)
                for lang, seed, sweeps, u, digest in csv.reader(s) if int(lang) == i]


def main(a):
    a.output.mkdir(parents=True, exist_ok=True)
    binary = a.binary.resolve()
    with a.upper.open(encoding="utf-8") as f:
        prior = {int(t["language"]): t for t in csv.DictReader(f)}
    todo = []
    for i, _, _, m, h, _ in survey(a.archive):
        p = a.prices/f"{i:03d}.txt"
        out = a.output/f"{i:03d}.csv"
        if i not in prior or out.exists() or not p.exists():
            continue
        (idx, scale, prices), = parse(p.read_text(encoding="ascii"))
        assert idx == i
        low = check(h, scale, prices)[0]
        for folder in a.strengthened:
            f = folder/f"{i:03d}.json"
            if f.exists():
                data = json.loads(f.read_text(encoding="ascii"))
                low = max(low, check(h, data["scale"], data["prices"], data["paths"])[0])
        up = min([int(prior[i]["upper"])] +
                 [u for d in a.previous for u, *_ in runs(d, i)])
        if up > low:
            todo.append((low-up, i, h, low, out))
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        jobs = [pool.submit(trial, binary, i, h, low, out, a.first, a.count, a.sweeps)
                for _, i, h, low, out in sorted(todo)]
        for j in jobs:
            j.result()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in "archive binary upper prices output".split():
        p.add_argument(name, type=Path)
    p.add_argument("--previous", nargs="*", type=Path, default=[])
    p.add_argument("--strengthened", nargs="*", type=Path, default=[])
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--first", type=int, default=6)
    p.add_argument("--count", type=int, default=6)
    p.add_argument("--sweeps", type=int, default=384)
    main(p.parse_args())
