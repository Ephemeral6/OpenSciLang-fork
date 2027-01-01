"""Standalone reproducible check for Proto-Elamite reverse-label absence vs arithmetic balance.

Usage:
    python reproduce.py <path/to/proto_elamite.atf>

Expected public input:
    CDLI Proto-Elamite ATF export (1,597 records), SHA-256:
    43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2
    Source: https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000
"""
import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace
import numpy as np


if len(sys.argv) < 2:
    sys.exit("Usage: python reproduce.py <path/to/proto_elamite.atf>")

raw = Path(sys.argv[1]).read_bytes()
print("ATF SHA256", hashlib.sha256(raw).hexdigest())

# Fixed standard Proto-Elamite metrological scales (unit = 1/120, no parameter fitting).
weights = {
    "S": dict(N08A=60, N01=120, N14=1200, N34=7200, N48=72000, N45=432000),
    "D": dict(N01=120, N14=1200, N23=12000, N51=120000, N51G=120000, N54G=600000),
    "B": dict(N01=120, N14=1200, N34=7200, N51=14400, N54=144000),
    "C": dict(
        N39C=1, N30D=2, N30C=4, N24=12, N39B=24, N01=120,
        N14=720, N45=7200, N34=21600, N48=216000, N46=1296000,
    ),
}
weights["Bsuffix"] = {k + "B": v for k, v in weights["B"].items()}
weights["Csuffix"] = {k + "@b": v for k, v in weights["C"].items() if k not in ("N39C", "N48", "N46")}
for s in "SDBC":
    weights[s]["N02"] = 120

flag = re.compile(r"[#?!\[\]]|\.\.\.|\bx\b")


def extract(block):
    faces = {"@obverse": [], "@reverse": []}
    side = None
    seen = set()
    digits = set()
    nums = set()
    gap = bad = marked = False
    for line in map(str.strip, block.splitlines()):
        if line.startswith("@") and not line.startswith("@column"):
            side = line.split()[0]
        if side not in faces:
            continue
        if line.startswith("$") and re.search("broken|missing|illegible", line):
            gap = True
        if not re.match(r"\d", line):
            continue
        seen.add(side)
        body = line.partition(" ")[-1]
        marked |= bool(flag.search(body))
        if re.search(r"\d+\(N", body):
            digits.add(side)
        label, sep, q = body.partition(",")
        if not sep:
            start = re.search(r"(?<!\S)\[?(?:\d+|n)\([Nn]", body)
            if start:
                label, q = body[: start.start()], body[start.start() :]
        if not q.strip():
            continue
        bad |= not sep or "," in q
        if re.search(r"\d+\(N", q):
            nums.add(side)
        last = (re.sub(r"[#!?\[\]]", "", label).split() or [""])[-1]
        tag = last if re.fullmatch(r"M\d+\S*", last) else None
        parts = []
        for token in q.split():
            m = re.fullmatch(r"\[?(\d+)\((N[\w@]+)\)[#?!\]]*", token)
            if not m:
                parts = []
                break
            parts.append((m[2], int(m[1])))
        vals = {
            s: sum(w.get(d, 0) * c for d, c in parts)
            for s, w in weights.items()
            if parts and all(d in w for d, c in parts)
        }
        faces[side].append(
            SimpleNamespace(
                tag=tag,
                q=q.strip(),
                parts=parts,
                vals={s: v for s, v in vals.items() if v > 0},
                dirty=bool(flag.search(label + " " + q)),
            )
        )
    o, r = faces.values()
    clean = not any(f.dirty for f in o + r)
    return SimpleNamespace(
        id=block.split()[0],
        o=o,
        r=r,
        n=len(o),
        m=len(r),
        counts=[len(z) == 2 for z in (seen, digits, nums)],
        clean=clean,
        intact=clean and not gap and not bad,
        strict=not (marked or gap or bad),
    )


def assign(tags, targets):
    if len(targets) == 1:
        return [tuple(range(len(tags)))]
    return [tuple(i for i, t in enumerate(tags) if t and t == u) for u in targets]


blocks = re.split(r"(?m)^&", raw.decode())[1:]
alltabs = list(map(extract, blocks))
assert len(set(a.id for a in alltabs)) == len(alltabs)
tabs = [a for a in alltabs if a.n and a.m]
print(
    "records, numbered both, numeric anywhere both, numeric amount both, fields both, R fields:",
    len(alltabs),
    *map(sum, zip(*(a.counts for a in alltabs))),
    len(tabs),
    sum(a.m for a in tabs),
)

eligible = []
for a in tabs:
    a.mode = "single" if a.m == 1 else "multi"
    a.groups = assign([f.tag for f in a.o], [f.tag for f in a.r])
    source = set(weights).intersection(*(f.vals for f in a.o))
    a.scales = [s for s in weights if s in source and all(s in f.vals for f in a.r)]
    if a.scales:
        a.amountclean = not any(flag.search(f.q) for f in a.o + a.r)
        eligible.append(a)


def base(t):
    return re.match(r"M\d+", t)[0]


def masks(b, tags):
    side = False
    exact = set()
    parts = set()
    for line in map(str.strip, b.splitlines()):
        if line.startswith("@") and not line.startswith("@column"):
            side = line.split()[0] == "@obverse"
        if not side or not re.match(r"\d", line):
            continue
        label = re.sub(r"[#!?\[\]]", "", line.partition(" ")[2].partition(",")[0])
        for t in label.split():
            if re.fullmatch(r"M\d+\S*", t):
                exact.add(t)
            parts.update(re.findall(r"M\d+(?:~[A-Za-z0-9_]+)?(?:@[A-Za-z0-9_]+)?", t))
    parts |= exact
    return [
        not set(tags) <= z if not fold else not set(map(base, tags)) <= set(map(base, z))
        for z in (exact, parts)
        for fold in (False, True)
    ]


rows = []
for a, b in zip(alltabs, blocks):
    if not a.m or not all(f.tag for f in a.r):
        continue
    a.tags = tuple(f.tag for f in a.r)
    a.absent = masks(b, a.tags)
    a.no288 = all(base(t) != "M288" for t in a.tags)
    a.full = all(f.tag for f in a.o)
    a.signed = any(f.tag for f in a.o)
    a.delta = {s: sum(f.vals[s] for f in a.o) - sum(f.vals[s] for f in a.r) for s in getattr(a, "scales", [])}
    a.fail = 0 not in a.delta.values() if a.delta else None
    rows.append(a)


def rate(z):
    return "%d/%d" % (sum(a.fail for a in z), len(z))


def match(z, i, key):
    d = defaultdict(list)
    for a in z:
        d[key(a)].append(a)
    A = []
    P = []
    dist = [1]
    k = 0
    obs = 0
    expected = 0
    for g in d.values():
        h = sum(a.absent[i] for a in g)
        n = len(g)
        f = sum(a.fail for a in g)
        if not 0 < h < n:
            continue
        k += 1
        expected += h * f / n
        A.extend(a for a in g if a.absent[i])
        P.extend(a for a in g if not a.absent[i])
        obs += sum(a.fail and a.absent[i] for a in g)
        dist = np.convolve(
            dist,
            [math.comb(f, j) * math.comb(n - f, h - j) / math.comb(n, h) for j in range(h + 1)],
        )
    return (k, rate(A), rate(P), obs, round(expected, 3), format(float(sum(dist[obs:])), ".7g"))


for single in [True, False]:
    data = [a for a in rows if (a.m == 1) == single]
    z = [a for a in data if a.delta]
    print(
        "single" if single else "multi",
        "all R readable:", len(data),
        "comparable:", len(z),
        "unknown:", len(data) - len(z),
    )
    for i, name in enumerate(["exact", "variants", "compound", "both"]):
        for label, test in [
            ("all", lambda a: True),
            ("n>=2", lambda a: a.n >= 2),
            ("full", lambda a: a.full),
            ("amountclean", lambda a: a.amountclean),
            ("strict", lambda a: a.strict),
            ("no288", lambda a: a.no288),
        ]:
            g = list(filter(test, z))
            print(
                name, label,
                "absent", rate([a for a in g if a.absent[i]]),
                "present", rate([a for a in g if not a.absent[i]]),
                "matched(sign,n)", match(g, i, lambda a: (a.tags, a.n)),
            )
    if single:
        bal = [a for a in z if not a.fail]
        first_match = sum(1 for a in bal if a.o and a.o[0].tag == a.tags[0])
        print("single balanced:", len(bal), "first obverse entry final sign matches R:", first_match)
