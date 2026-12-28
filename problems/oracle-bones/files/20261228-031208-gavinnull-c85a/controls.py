#!/usr/bin/env python3
"""Controls for prevctx.py: shuffle characters inside each inscription (5 seeds) and
remove every 在 (replaced by □, so it no longer counts). Usage: python -I controls.py corpus.json"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prevctx import occ_rows, share, SET3, TARGET


def rank_of(pieces):
    occ = occ_rows(pieces)
    st = {c: share(v, SET3) for c, v in occ.items() if len(v) >= 20}
    k, n = st[TARGET]
    return k, n, 1 + sum(a / b > k / n for a, b in st.values()), len(st)


def main(path):
    with open(path, encoding="utf-8") as f:
        pieces = json.load(f)
    print("original", rank_of(pieces))
    for seed in range(5):
        rng = random.Random(seed)
        sh = [[p, [rng.sample(l, len(l)) for l in lines]] for p, lines in pieces]
        print("shuffle seed", seed, rank_of(sh))
    nz = [[p, [["□" if c == "在" else c for c in l] for l in lines]] for p, lines in pieces]
    print("drop 在 (target k, n, rank, chars)", rank_of(nz))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1])
