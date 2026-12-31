"""Run python audit.py FILE.atf with discovery.csv beside this script."""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re

ATF = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
CSV = "e645e593fa39bc2ecc316144b7a8531ac0954825b886fe07e4f8b23697e4922d"
FOCUS = "P008186"
TOKEN = re.compile(r"\[?([0-9]+|n|x)\((N[\w@]+)\)[#?!\]]*")
C = dict(N01=60, N14=360, N39B=12, N24=6, N30D=1, N30C=2, N45=3600, N34=10800)
W = dict(N45=600, N14=60, N01=10, N39B=2, N24=1)


def check(actual, expected):
    if actual != expected:
        raise ValueError(f"expected {expected!r}, got {actual!r}")


def load(path):
    data = path.read_bytes()
    check(sha256(data).hexdigest(), ATF)
    table = Path(__file__).with_name("discovery.csv").read_text(encoding="ascii")
    check(sha256(table.encode()).hexdigest(), CSV)
    splits = dict(train={}, dev={}, outside={})
    ids = {}
    for row in csv.DictReader(table.splitlines()):
        p = row["id"]
        check(p in ids, False)
        ids[p] = row["split"]
    seen = set()
    for block in re.split(r"(?m)^&", data.decode("utf8")):
        if not re.match(r"P[0-9]{6}\b", block):
            continue
        p = block[:7]
        if int(sha256(p.encode()).hexdigest()[:8], 16) % 100 >= 80:
            continue
        check(p in seen, False)
        seen.add(p)
        splits[ids.get(p, "outside")][p] = block
    check(set(ids) - seen, set())
    check([len(s) for s in splits.values()], [276, 161, 820])
    return splits


def lines(block, full=False):
    side = None
    for raw in block.splitlines():
        line = raw.strip()
        if line.startswith("@") and not line.startswith("@column"):
            side = line[1:]
        elif (full and re.match(r"^\d", line)) or re.match(r"^\d+'*\.", line):
            yield side, line


def groups(line, allow_x=False):
    run = []
    for word in line.split() + [""]:
        m = TOKEN.fullmatch(word)
        if m and (allow_x or m[1] != "x"):
            run.append((int(m[1]) if m[1].isdigit() else None, m[2]))
        elif run:
            yield run
            run = []


def scan(name, blocks):
    hits = []
    pairs = starts = 0
    for p, block in sorted(blocks.items()):
        for side, line in lines(block, full=True):
            for g in groups(line, True):
                for (_, a), (_, b) in zip(g, g[1:]):
                    pairs += 1
                    starts += a == 'N01'
                    if a == b == 'N01':
                        hits.append(p)
                        print(name, p, side, line)
    print(name, len(blocks), pairs, starts, len(hits))
    check((pairs, starts), {"train": (987, 181), "dev": (661, 145), "outside": (940, 188)}[name])
    return hits


def arithmetic(block):
    tokens = []
    for side, line in lines(block):
        sign = {"obverse": 1, "reverse": -1}[side]
        for pos, word in enumerate(line.partition(",")[2].split(), 1):
            m = TOKEN.fullmatch(word)
            if not m or not m[1].isdigit():
                raise ValueError("unparsed amount")
            tokens.append((sign, line.split()[0], pos, int(m[1]), m[2]))
    o, r = [sum(n*C[t] for s, _, _, n, t in tokens if s == face) for face in (1, -1)]
    check((o, r, o-r), (6990, 4290, 2700))
    attempts = {}
    for i, (s, row, pos, n, t) in enumerate(tokens):
        for u in C:
            if t != u:
                attempts[i, u] = o-r + s*n*(C[u]-C[t])
    hits = [(tokens[i], u) for (i, u), residual in attempts.items() if residual == 0]
    check((len(tokens), len(attempts)), (26, 182))
    check(hits, [((-1, "1.", 2, 9, "N01"), "N14")])
    print("obverse reverse residual", *(Fraction(x, 60) for x in (o, r, o-r)))
    print(len(tokens), "tokens", len(attempts), "edits, zero residual", hits)


def control(train):
    # Separate five-place experiment. Generate edited totals by direct summation.
    donors = {}
    for p, block in train.items():
        faces = {"obverse": [], "reverse": []}
        for side, line in lines(block):
            if side in faces:
                faces[side].extend(groups(line))
        ob = [item for g in faces["obverse"] for item in g]
        if not ob or len(faces["reverse"]) != 1:
            continue
        rev = faces["reverse"][0]
        if not all(n and t in W for n, t in ob + rev):
            continue
        if not any(t in {"N45", "N39B", "N24"} for n, t in rev):
            continue
        donors[p] = sum(n*W[t] for n, t in ob)
        if p == FOCUS:
            fixed = rev
    own = donors.pop(FOCUS)
    baseline = sum(n*W[t] for n, t in fixed)
    values = Counter(sum(n*W[u if j == i else t] for j, (n, t) in enumerate(fixed))
                     for i, (_, old) in enumerate(fixed) for u in W if u != old)
    stats = (len(donors), sum(v == baseline for v in donors.values()),
             sum(v in values for v in donors.values()), sum(values.values()), values[own])
    check(stats, (25, 0, 0, 20, 1))
    print("Five-code train control: donors, already equal, closed, edits, own hits", stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atf", type=Path)
    pools = load(parser.parse_args().atf)
    arithmetic(pools["train"][FOCUS])
    control(pools["train"])
    for label, expected in zip(pools, [[FOCUS, "P008498"], [], ["P008556", "P008937"]]):
        check(scan(label, pools[label]), expected)
