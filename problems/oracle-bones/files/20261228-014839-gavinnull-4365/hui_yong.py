#!/usr/bin/env python3
"""Find 叀 ... 用 with 1..K items between them in corpus.json; split by 11 animal characters.

usage: python3 hui_yong.py corpus.json [K] [--list]
Items = tokens of the corpus line (a token may be several characters, e.g. 十一月, or [xxxxx]).
For each 叀 the first 用 after it is taken; the hit counts if 1 <= items between <= K.
"""
import json, sys
from collections import Counter

ANIMALS = set("牛羊豕犬牢廌牡牝彘雞豚")


def scan(corpus, K):
    hits = []
    for piece, lines in corpus:
        for li, line in enumerate(lines):
            for i, t in enumerate(line):
                if t != "叀":
                    continue
                for j in range(i + 1, len(line)):
                    if line[j] == "用":
                        if 1 <= j - i - 1 <= K:
                            hits.append((piece, li, i, line[i + 1:j], "".join(line)))
                        break
    return hits


def main():
    corpus = json.load(open(sys.argv[1], encoding="utf-8"))
    K = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2].isdigit() else 3
    hits = scan(corpus, K)
    animal = [h for h in hits if any(c in ANIMALS for t in h[3] for c in t)]
    other = [h for h in hits if h not in animal]
    print(f"K={K}: hits={len(hits)} lines={len({(h[0], h[1]) for h in hits})} pieces={len({h[0] for h in hits})} animal={len(animal)} other={len(other)}")
    cnt = Counter(c for h in animal for c in {c for t in h[3] for c in t} if c in ANIMALS)
    print("animal char counts (per hit):", dict(cnt.most_common()))
    if "--list" in sys.argv:
        for tag, rows in (("ANIMAL", animal), ("OTHER", other)):
            for p, li, i, mid, line in rows:
                print(tag, p, "|" + "".join(mid) + "|", line)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
