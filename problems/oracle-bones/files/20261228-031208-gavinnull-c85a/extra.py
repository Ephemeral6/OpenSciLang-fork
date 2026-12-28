#!/usr/bin/env python3
"""Extra checks: (a) denominator without damaged AND line-start previous characters;
(b) shuffle control over 20 seeds: target share and rank among chars with >=20 occurrences.
Usage: python extra.py corpus.json"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prevctx import occ_rows, share, SET3, TARGET


def main(path):
    with open(path, encoding="utf-8") as f:
        pieces = json.load(f)
    occ = occ_rows(pieces)
    st = {}
    for c, v in occ.items():
        if len(v) >= 20:
            vv = [r for r in v if r[3] not in ("□", "^")]
            if vv:
                st[c] = share(vv, SET3)
    top = sorted(st.items(), key=lambda kv: -kv[1][0] / kv[1][1])[:4]
    print("excl □ and ^:", top)
    out = []
    for seed in range(20):
        rng = random.Random(seed)
        sh = [[p, [rng.sample(l, len(l)) for l in lines]] for p, lines in pieces]
        o = occ_rows(sh)
        s = {c: share(v, SET3) for c, v in o.items() if len(v) >= 20}
        k, n = s[TARGET]
        rk = 1 + sum(a / b > k / n for a, b in s.values())
        best = max(a / b for a, b in s.values())
        out.append((seed, k, n, rk, round(best, 3)))
    print("shuffle (seed, k, n, rank, best share):", out)
    print("rank 1 in", sum(r[3] == 1 for r in out), "of 20 seeds; rank <=10 in", sum(r[3] <= 10 for r in out))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1])
