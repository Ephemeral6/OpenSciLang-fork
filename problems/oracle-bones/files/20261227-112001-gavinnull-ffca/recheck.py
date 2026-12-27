#!/usr/bin/env python3
"""Independent re-implementation (written from the record's prose only, not its
code) of the frame counts for [2lep3], plus a narrower variant.

Frames for a token at position i of an inscription (list of tokens):
  CMD : previous token 令 or 乎, or 叀 X 令
  AGT : next token 叶/以/率, or next two tokens 弗其 / 弗翦 / 其翦
  PLC : previous token 于/在/自
  NAME = CMD or AGT          (counted per piece)
  STRICT = CMD or "X 叶 王 史"                          (my stricter command / king's-affairs slot)
  NARROW = CMD or "X 叶|□ 王 史" or "X ? 叶|□ 王 史"    (STRICT plus one intervening token and damaged 叶)
Usage: python recheck.py corpus.json
"""
import json, random, sys
from collections import defaultdict

TARGET = "[2lep3]"


def frames(line, i):
    p1 = line[i - 1] if i >= 1 else None
    n1 = line[i + 1] if i + 1 < len(line) else None
    n2 = line[i + 2] if i + 2 < len(line) else None
    f = set()
    if p1 in ("令", "乎") or (p1 == "叀" and n1 == "令"):
        f.add("CMD")
    if n1 in ("叶", "以", "率") or (n1, n2) in (("弗", "其"), ("弗", "翦"), ("其", "翦")):
        f.add("AGT")
    if p1 in ("于", "在", "自"):
        f.add("PLC")
    if f & {"CMD", "AGT"}:
        f.add("NAME")
    rest = line[i + 1:i + 5]
    if "CMD" in f or rest[:3] == ["叶", "王", "史"]:
        f.add("STRICT")
    if "CMD" in f or any(rest[k:k + 3] in (["叶", "王", "史"], ["□", "王", "史"]) for k in (0, 1)):
        f.add("NARROW")
    return f


def layer(piece):
    if piece.startswith("HD"):
        return "HD"
    n = int("".join(c for c in piece[1:] if c.isdigit()))
    for hi, name in ((19753, "P1"), (22536, "P1fu"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return name
    return "other"


def main():
    data = json.load(open(sys.argv[1], encoding="utf-8"))
    pieces = defaultdict(set)
    hit = defaultdict(lambda: defaultdict(set))
    positions = []
    for piece, lines in data:
        for li, line in enumerate(lines):
            for i, ch in enumerate(line):
                if ch == "□":
                    continue
                pieces[ch].add(piece)
                positions.append((piece, li, i))
                for f in frames(line, i):
                    hit[ch][f].add(piece)
    t = TARGET
    n = len(pieces[t])
    print(f"{t}: pieces {n}")
    for f in ("CMD", "AGT", "PLC", "NAME", "STRICT", "NARROW"):
        print(f"  {f}: {len(hit[t][f])}  {sorted(hit[t][f])}")
    print(f"  NAME-NARROW: {sorted(hit[t]['NAME'] - hit[t]['NARROW'])}")
    print(f"  NARROW-NAME: {sorted(hit[t]['NARROW'] - hit[t]['NAME'])}")

    big = [c for c in pieces if len(pieces[c]) >= 20]
    print(f"\nchars on >=20 pieces: {len(big)}")
    for key in ("NAME", "STRICT", "NARROW"):
        rows = sorted(((len(hit[c][key]) / len(pieces[c]), c) for c in big), reverse=True)
        order = [c for _, c in rows]
        vals = sorted(r for r, _ in rows)
        rt = len(hit[t][key]) / n
        above = sum(r > rt for r in vals)
        tied = sum(r == rt for r in vals) - 1
        print(f"\n[{key}] median {vals[len(vals) // 2]:.3f}; 2lep3 rank {order.index(t) + 1}"
              f" (chars strictly above: {above}, tied with: {tied})")
        for r, c in rows[:12]:
            print(f"  {order.index(c) + 1:>3} {c} {len(hit[c][key])}/{len(pieces[c])} = {r:.3f}")
        for c in ("畢", "雀", "戉", "沚"):
            if c in order:
                print(f"  control {c}: rank {order.index(c) + 1}, {len(hit[c][key])}/{len(pieces[c])} = {len(hit[c][key]) / len(pieces[c]):.3f}")
        print(f"  top-5% cutoff rank {round(0.05 * len(big))}, top-20% cutoff rank {round(0.2 * len(big))}")

    # pseudo-character null: 66 distinct random pieces, one random token position each
    lines_of = {p: ls for p, ls in data}
    by_piece = defaultdict(list)
    for p, li, i in positions:
        by_piece[p].append((li, i))
    plist = list(by_piece)
    rng = random.Random(12345)
    res = []
    for _ in range(1000):
        k = 0
        for p in rng.sample(plist, n):
            li, i = rng.choice(by_piece[p])
            k += "NAME" in frames(lines_of[p][li], i)
        res.append(k / n)
    res.sort()
    print(f"\npseudo NAME: mean {sum(res) / len(res):.3f}, 97.5% {res[974]:.3f}, max {res[-1]:.3f}")

    # error injection: blank two tokens on each side of every 2lep3
    inj = set()
    for p, ls in data:
        for line in ls:
            for i, ch in enumerate(line):
                if ch == t:
                    m = list(line)
                    for j in (i - 2, i - 1, i + 1, i + 2):
                        if 0 <= j < len(m):
                            m[j] = "□"
                    if "NAME" in frames(m, i):
                        inj.add(p)
    print(f"injection NAME pieces: {len(inj)}/{n}")

    # dedup per reliability.py rule (one row per piece; >=60% shared tokens => duplicate)
    rows = []
    for p, ls in data:
        for line in ls:
            if t in line:
                hidden = ["◎" if c == t else c for c in line]
                rows.append((p, line, set(hidden) - {"□", "◎"}))
    keep = []
    for r in rows:
        if not any(r[0] == o[0] or len(r[2] & o[2]) >= 0.6 * len(r[2] | o[2]) for o in keep):
            keep.append(r)
    cnt = defaultdict(int)
    for p, line, _ in keep:
        fs = set()
        for i, ch in enumerate(line):
            if ch == t:
                fs |= frames(line, i)
        for f in fs:
            cnt[f] += 1
    print(f"dedup kept {len(keep)}: " + ", ".join(f"{f} {cnt[f]}" for f in ("NAME", "CMD", "AGT", "PLC", "NARROW")))

    # layers
    lay = defaultdict(lambda: defaultdict(int))
    for p in pieces[t]:
        L = layer(p)
        lay[L]["n"] += 1
        for f in ("NAME", "PLC", "AGT", "CMD"):
            lay[L][f] += p in hit[t][f]
    print("layers:", {L: dict(v) for L, v in sorted(lay.items())})


if __name__ == "__main__":
    main()
