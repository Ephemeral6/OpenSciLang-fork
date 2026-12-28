"""Independent recount of 叀...用 pairs in corpus.json (standard library only).

Usage: python3 recount_zy.py path/to/corpus.json [--list]
"""
import json
import re
import sys
from collections import Counter

ANIMALS = set("牛牢犬廌雞彘羊豚牝豖牡豕馬")
CODE = re.compile(r"^\[[^\]]+\]$")


def is_unknown(item):
    return item == "□" or bool(CODE.match(item))


def split_chars(line):
    out = []
    for item in line:
        if is_unknown(item) or len(item) == 1:
            out.append(item)
        else:
            out.extend(list(item))
    return out


def pairs(corpus, split, lo, hi, take_all=False):
    """Yield (piece, line_no, line, i, j) for 叀 at i and 用 at j in the same line."""
    for piece, lines in corpus:
        for n, raw in enumerate(lines, 1):
            line = split_chars(raw) if split else list(raw)
            for i, a in enumerate(line):
                if a != "叀":
                    continue
                for j in range(i + 1, len(line)):
                    if line[j] != "用":
                        continue
                    gap = j - i - 1
                    if lo <= gap <= hi:
                        yield piece, n, line, i, j
                        if not take_all:
                            break


def summarize(ps, exclude_buyong=False, dedupe=False):
    seen = set()
    tot = ani = sus = sus_na = pos = pos_na = 0
    rows = []
    for piece, n, line, i, j in ps:
        if exclude_buyong and line[j - 1] == "不":
            continue
        if dedupe:
            key = (piece, "".join(line), i, j)
            if key in seen:
                continue
            seen.add(key)
        mid = line[i + 1:j]
        has_a = any(ch in ANIMALS for it in mid if not is_unknown(it) for ch in it)
        k = sum(is_unknown(it) for it in mid)
        tot += 1
        ani += has_a
        if k:
            sus += 1
            pos += k
            if not has_a:
                sus_na += 1
                pos_na += k
            rows.append((piece, n, i + 1, j + 1, "".join(line), k, has_a))
    return (tot, ani, sus, sus_na, pos, pos_na), rows


def main():
    corpus = json.load(open(sys.argv[1], encoding="utf-8"))
    nlines = sum(len(ls) for _, ls in corpus)
    print("pieces", len(corpus), "lines", nlines)
    configs = [
        ("orig 1-4", False, 1, 4, False, False, False),
        ("split 1-4", True, 1, 4, False, False, False),
        ("orig 0-3", False, 0, 3, False, False, False),
        ("orig 1-3", False, 1, 3, False, False, False),
        ("orig 0-4 all pairs", False, 0, 4, True, False, False),
        ("orig 1-4 dedupe piece+text+pos", False, 1, 4, False, False, True),
        ("orig 1-4 excl 不用", False, 1, 4, False, True, False),
        ("split 1-4 excl 不用", True, 1, 4, False, True, False),
        ("orig 1-9", False, 1, 9, False, False, False),
        ("orig 0-99 first", False, 0, 99, False, False, False),
        ("orig 0-99 all pairs", False, 0, 99, True, False, False),
    ]
    print("config | total animal suspect suspect_noanimal positions positions_noanimal")
    keep = {}
    for name, split, lo, hi, allp, exb, dd in configs:
        s, rows = summarize(pairs(corpus, split, lo, hi, allp), exb, dd)
        keep[name] = rows
        print(name, "|", *s)
    # max gap among first-用 pairs
    gaps = [j - i - 1 for _, _, _, i, j in pairs(corpus, False, 0, 999)]
    print("first-用 pairs any gap:", len(gaps), "max gap:", max(gaps))
    # same selected set for both splittings once 不用 excluded?
    a = {(p, n, ''.join(l)) for p, n, l, i, j in pairs(corpus, False, 1, 4) if l[j - 1] != "不"}
    b = {(p, n, ''.join(l)) for p, n, l, i, j in pairs(corpus, True, 1, 4) if l[j - 1] != "不"}
    print("excl 不用 orig vs split identical lines:", a == b, len(a), len(b))
    rows = keep["orig 1-4"]
    print("suspect pieces:", len({r[0] for r in rows}))
    print("no-animal position distribution:", sorted(Counter(r[5] for r in rows if not r[6]).items()))
    allrows = list(pairs(corpus, False, 1, 4))
    hd = [p for p, *_ in allrows if p.startswith("HD")]
    print("HD pairs (orig 1-4):", len(hd), "pieces:", len(set(hd)))
    hd_buyong = [p for p, n, l, i, j in allrows if p.startswith("HD") and l[j - 1] == "不"]
    print("HD 不用 pairs:", len(hd_buyong))
    # animal char frequencies in split 1-4 (one count per pair per char occurrence)
    freq = Counter()
    for p, n, l, i, j in pairs(corpus, True, 1, 4):
        for it in l[i + 1:j]:
            if it in ANIMALS:
                freq[it] += 1
    print("animal char freq split 1-4:", dict(freq))
    if "--list" in sys.argv:
        for r in rows:
            print("\t".join(map(str, r)))
        print("-- extra suspects in 1-9 vs 1-4:")
        base = {(r[0], r[1], r[2]) for r in rows}
        for r in keep["orig 1-9"]:
            if (r[0], r[1], r[2]) not in base:
                print("\t".join(map(str, r)))


if __name__ == "__main__":
    main()
