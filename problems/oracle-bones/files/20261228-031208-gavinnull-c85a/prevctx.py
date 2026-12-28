#!/usr/bin/env python3
"""Independent recount of the share of occurrences preceded by 在/于/往, and its rank.
Usage: python -I prevctx.py corpus.json
Standard library only. Counting as in usage.py: every non-□ position is one occurrence;
the previous character at line start is '^'."""
import json, math, sys
from collections import defaultdict

SET3, SET2 = {"在", "于", "往"}, {"在", "往"}
TARGET = "[tq26t]"


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def occ_rows(pieces):
    """char -> list of (piece, line_index, position, prev)"""
    out = defaultdict(list)
    for piece, lines in pieces:
        for li, line in enumerate(lines):
            for i, ch in enumerate(line):
                if ch != "□":
                    out[ch].append((piece, li, i, line[i - 1] if i else "^"))
    return out


def wilson_low(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    return (p + z * z / (2 * n) - z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / d


def rank(stats, key, target=TARGET):
    """stats: char -> (k, n). rank = 1 + number of chars with strictly higher key."""
    if target not in stats:
        return None, []
    mine = key(*stats[target])
    order = sorted(stats.items(), key=lambda kv: (-key(*kv[1]), kv[0]))
    higher = sum(1 for c, v in stats.items() if key(*v) > mine)
    ties = [c for c, v in stats.items() if c != target and key(*v) == mine]
    return 1 + higher, order[:4], ties


def share(rows, S):
    return sum(r[3] in S for r in rows), len(rows)


def report(label, stats, key=lambda k, n: k / n):
    r = rank(stats, key)
    if r[0] is None:
        print(f"{label}: chars={len(stats)} target absent")
        return
    rk, top, ties = r
    k, n = stats[TARGET]
    tops = "  ".join(f"{c} {a}/{b}" for c, (a, b) in top)
    print(f"{label}: chars={len(stats)} target {k}/{n}={k/n:.3f} rank={rk} ties={ties[:6]} | top: {tops}")


def dedup(rows, pieces_lines):
    """reliability.py-style: first occurrence per line; one row per piece;
    drop a row whose word set (line minus the char, □, ◎) is >=60% alike with a kept row."""
    seen_line, cand = set(), []
    for r in rows:
        key = (r[0], r[1])
        if key in seen_line:
            continue
        seen_line.add(key)
        cand.append(r)
    keep = []
    for r in cand:
        line = pieces_lines[r[0]][r[1]]
        ch = line[r[2]]
        w = set(c for c in line if c != ch) - {"□", "◎"}
        if not any(r[0] == o[0] or len(w & ow) >= 0.6 * len(w | ow) for o, ow in keep):
            keep.append((r, w))
    return [r for r, _ in keep]


def main(path):
    pieces = load(path)
    pl = {p: lines for p, lines in pieces}
    occ = occ_rows(pieces)
    t = occ[TARGET]
    prev = defaultdict(int)
    for r in t:
        prev[r[3]] += 1
    print("target occurrences", len(t), "pieces", len({r[0] for r in t}),
          "HD", sum(r[0].startswith("HD") for r in t), "prev", dict(prev))
    for r in t:
        print("  ", r[0], r[1], r[2], r[3], "".join(pl[r[0]][r[1]]))

    base = {c: share(v, SET3) for c, v in occ.items() if len(v) >= 20}
    report("base >=20 在于往", base)
    report("base >=20 Wilson LB", base, key=wilson_low)
    print("   target Wilson LB %.3f" % wilson_low(*base[TARGET]))
    nd = {}
    for c, v in occ.items():
        if len(v) >= 20:
            vv = [r for r in v if r[3] != "□"]
            if vv:
                nd[c] = share(vv, SET3)
    report("excl damaged prev", nd)
    report("base >=20 在往", {c: share(v, SET2) for c, v in occ.items() if len(v) >= 20})
    for th in (10, 15, 25, 30, 50):
        report(f"threshold {th}", {c: share(v, SET3) for c, v in occ.items() if len(v) >= th})

    # identical-inscription dedup, two variants
    for scope in ("piece", "global"):
        seen, kept = set(), []
        for p, lines in pieces:
            new = []
            for line in lines:
                key = (p, tuple(line)) if scope == "piece" else tuple(line)
                if key in seen:
                    continue
                seen.add(key)
                new.append(line)
            kept.append([p, new])
        o2 = occ_rows(kept)
        st = {c: share(v, SET3) for c, v in o2.items() if len(v) >= 20}
        report(f"identical-dedup ({scope}) recount >=20", st)
        st = {c: share(o2[c], SET3) for c in base if c in o2}
        report(f"identical-dedup ({scope}) same 358", st)

    # per-char dedup within the 358
    dd = {c: dedup(v, pl) for c, v in occ.items()}
    print("target dedup rows", [(r[0], r[3]) for r in dd[TARGET]])
    report("dedup within 358 在于往", {c: share(dd[c], SET3) for c in base})
    report("dedup within 358 在往", {c: share(dd[c], SET2) for c in base})
    big = {c: v for c, v in dd.items() if len(v) >= 8}
    report("dedup >=8 rows 在于往", {c: share(v, SET3) for c, v in big.items()})
    report("dedup >=8 rows 在往", {c: share(v, SET2) for c, v in big.items()})

    # HD only
    hd = {c: [r for r in v if r[0].startswith("HD")] for c, v in occ.items()}
    report("HD only >=20", {c: share(v, SET3) for c, v in hd.items() if len(v) >= 20})
    h = {c: [r for r in v if not r[0].startswith("HD")] for c, v in occ.items()}
    report("H only >=20", {c: share(v, SET3) for c, v in h.items() if len(v) >= 20})

    for c in ["河", "岳", "父", "商", "田", "王", "牛", "伐", "[yo5h3]", "𫻨", "兇", "休", "兮"]:
        k, n = share(occ[c], SET3)
        k2, _ = share(occ[c], SET2)
        d = dd[c]
        print(f"control {c}: 在于往 {k}/{n} 在往 {k2}/{n} dedup {share(d, SET3)} {share(d, SET2)}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1])
