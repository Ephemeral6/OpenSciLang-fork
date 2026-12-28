"""Recount "叀 ... 用" spans whose middle contains □ or an undeciphered [xxxxx] sign.

Usage: python -I -X utf8 hui_yong_recount.py problems/oracle-bones/data/corpus.json

Variants:
  unit  : "tok" = corpus tokens as stored; "chr" = multi-character tokens split into
          single characters ([xxxxx] stays one unit)
  gaps  : number of units allowed between 叀 and 用 (1-3 or 1-4; 0 is included in the
          total count but can never contain an uncertain unit)
  mode  : "first" = only the first 用 after each 叀 within the window;
          "all" = every 用 within the window
Reported per variant: total spans (gap 0..max), spans with uncertain middle, distinct
lines with such a span, distinct (piece, line text) pairs, and uncertain unit positions
(counted once per span, and once per distinct 叀 occurrence).
"""
import json
import sys

ANIMALS = set("牛牢犬廌雞鷄彘羊豚牝豖牡豕馬")


def units(line, how):
    if how == "tok":
        return list(line)
    out = []
    for t in line:
        if t.startswith("["):
            out.append(t)
        else:
            out.extend(t)
    return out


def uncertain(u):
    return u == "□" or u.startswith("[")


def main(path):
    data = json.load(open(path, encoding="utf-8"))
    for how in ("tok", "chr"):
        for maxgap in (3, 4):
            for mode in ("first", "all"):
                total = 0
                spans = []
                for piece, lines in data:
                    for li, line in enumerate(lines):
                        u = units(line, how)
                        for i, x in enumerate(u):
                            if x != "叀":
                                continue
                            for k in range(1, maxgap + 2):
                                j = i + k
                                if j >= len(u):
                                    break
                                if u[j] == "用":
                                    total += 1
                                    mid = u[i + 1:j]
                                    if any(uncertain(m) for m in mid):
                                        spans.append((piece, li, i, j, tuple(mid)))
                                    if mode == "first":
                                        break
                lines_set = {(p, li) for p, li, *_ in spans}
                texts = {(p, "".join(data_line(data, p, li))) for p, li in lines_set}
                pos_span = sum(sum(uncertain(m) for m in s[4]) for s in spans)
                by_hui = {}
                for p, li, i, j, mid in spans:
                    by_hui[(p, li, i)] = max(by_hui.get((p, li, i), 0), sum(uncertain(m) for m in mid))
                noanimal = sum(1 for s in spans if not (set("".join(s[4])) & ANIMALS))
                print(f"{how} gap1-{maxgap} {mode}: total={total} uncertain_spans={len(spans)} "
                      f"no_animal={noanimal} lines={len(lines_set)} distinct_texts={len(texts)} "
                      f"positions_per_span={pos_span} positions_per_hui={sum(by_hui.values())}")
                if how == "tok" and mode == "first":
                    for p, li, i, j, mid in spans:
                        print("   ", p, "".join(mid), "|", "".join(data_line(data, p, li)))


_index = {}


def data_line(data, piece, li):
    if not _index:
        _index.update({p: ls for p, ls in data})
    return _index[piece][li]


if __name__ == "__main__":
    main(sys.argv[1])
