"""Exact recheck of the saved window configurations (win_best.jsonl).

search_w.py counts window neighbours with a 1e-9 tolerance. Here the decimal
coordinates are read as exact rationals, scaled by a rational s >= 1/sep so that
all pairs are >= 1 exactly, and tau' is tau rounded up to 12 decimals (enlarged
further if needed). Degrees and common counts in [1, 1+tau'] are then counted
with exact squared distances. usage: python -I wincheck.py win_best.jsonl
"""
import sys, json, math
from fractions import Fraction as F


def d2(p, q):
    return sum((a - b) ** 2 for a, b in zip(p, q))


for line in open(sys.argv[1]):
    d = json.loads(line, parse_float=F)
    P = d["P"]; M = len(P)
    m2 = min(d2(P[i], P[j]) for i in range(M) for j in range(i + 1, M))
    s = F(math.ceil(1e15 / math.sqrt(m2)), 10 ** 15)
    while s * s * m2 < 1:
        s += F(1, 10 ** 15)
    P = [[s * c for c in p] for p in P]
    t = F(math.ceil(d["tau"] * 10 ** 12), 10 ** 12)
    win = lambda z: {j for j in range(M) if j != z and 1 <= d2(P[z], P[j]) <= (1 + t) ** 2}
    while len(win(0)) < 12 or len(win(1)) < 12:
        t += F(1, 10 ** 12)
    w0, w1 = win(0), win(1)
    out = [d2(P[z], P[j]) for z in (0, 1) for j in range(M) if j != z and j not in (w0, w1)[z]]
    sep_ok = all(d2(P[i], P[j]) >= 1 for i in range(M) for j in range(i + 1, M))
    margin = math.sqrt(min(out)) - float(1 + t)
    print(f"k={d['k']} tau_saved={float(d['tau']):.15f} s-1={float(s - 1):.2e} tau'={t * 10 ** 12}e-12 "
          f"sep>=1:{sep_ok} deg=({len(w0)},{len(w1)}) common={len((w0 & w1) - {0, 1})} "
          f"margin={margin:.4f}")
