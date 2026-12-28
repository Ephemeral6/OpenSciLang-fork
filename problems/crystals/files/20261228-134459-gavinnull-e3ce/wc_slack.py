"""Slack of the lj-weighted-centres certificates at short range (exact rational evaluation).

S(r) = V(r) + sum_j lambda_j g_j(r) - h(r/s), with g_j(r) = -37/2 for 0 < r <= 0.91.
usage: python wc_slack.py solution.json [solution96.json ...]
"""
import json, sys
from fractions import Fraction as Q
from math import comb, factorial


def hfun(p, u):
    y = u * u
    tot = Q(0)
    for j, pj in enumerate(p):
        if pj == 0:
            continue
        n = j + 4
        num = sum((-1) ** l * comb(n, 2 * l + 1) * y ** l for l in range((n - 1) // 2 + 1))
        tot += pj * factorial(j + 3) * num / (1 + y) ** n
    return tot


def V(r):
    return r ** -12 - 2 * r ** -6


for fn in sys.argv[1:]:
    d = json.load(open(fn))
    s = Q(d['s']); p = [Q(x) for x in d['p']]
    lam = [Q(L[4]) for L in d['layers']]
    w = sum(lam); h0 = hfun(p, Q(0))
    print(fn, ' h(0) =', float(h0), ' sum lambda =', float(w), ' cost h(0)/2+5w =', float(h0 / 2 + 5 * w))
    a = Q(738863, 10 ** 6)
    print('  V(a) - 37/2 w - h(0) =', float(V(a) - Q(37, 2) * w - h0), '(> 0 => all r <= a slack, since |h| <= h(0))')
    best = None
    for k in range(0, 341):
        r = Q(70, 100) + Q(k, 1000)         # 0.700 .. 1.040
        if r > Q(91, 100):
            break
        S = V(r) - Q(37, 2) * w - hfun(p, r / s)
        if best is None or S < best[0]:
            best = (S, r)
        if k % 20 == 0:
            print(f'  r={float(r):.3f}  h(r/s)={float(hfun(p, r / s)):+.6f}  V={float(V(r)):+.6f}  slack={float(S):.6f}')
    print('  min slack on grid 0.700..0.910 step 0.001:', float(best[0]), 'at r =', float(best[1]))
