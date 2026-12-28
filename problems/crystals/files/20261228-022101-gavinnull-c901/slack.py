"""Slack of the 80-degree lj-weighted-centres certificate (solution.json), written from the
formulas in sections 1, 3, 5, 6 of that record (not from find.py / check.py / limits.py).

S(r) = V(r) + sum_j lam_j g_j(r) - h(r/2);  the certificate needs S >= 0.
The far charges (r > 1.35) only enter g with a minus sign; if S > 0 there with margin,
those rows are slack at this solution, so relaxing (dropping) the charges keeps it optimal
for the same LP family (complementary slackness), i.e. dual mass zero there.
Floating evaluation with mpmath (60 digits) on a grid; not a proof.
Usage: python slack.py solution.json
"""
import json, sys
from fractions import Fraction as Q
from math import factorial, comb
import mpmath as mp

mp.mp.dps = 60
D = json.load(open(sys.argv[1]))
s = mp.mpf(Q(D['s']).numerator) / Q(D['s']).denominator
p = [Q(c) for c in D['p']]
J, K, H = mp.mpf('0.910722'), mp.mpf('1.092018'), mp.mpf('2.209058')
z = mp.mpf(1) / 6
c = 1 - J / 2
layers = []
for a, m, b, Y, lam in D['layers']:
    a, m, b, Y = (mp.mpf(x) / 10000 for x in (a, m, b, Y))
    k = 2 * c * Y / (m + b)
    layers.append(dict(A=a * a, M=m * m, Z=b * b, Y=Y, k=k, o=Y * Y - k * m * b, s=1 - k,
                       lam=mp.mpf(Q(lam).numerator) / Q(lam).denominator))
# coefficients of h in y=(r/s)^2: term k^j -> (j+3)! sum_l (-1)^l C(j+4,2l+1) y^l / (1+y)^(j+4)
hcoef = [(mp.mpf(pj.numerator) / pj.denominator) * factorial(j + 3) for j, pj in enumerate(p)]


def h(r):
    y = (r / s) ** 2
    tot = mp.mpf(0)
    for j, cj in enumerate(hcoef):
        n = j + 4
        num = mp.fsum((-1) ** l * comb(n, 2 * l + 1) * y ** l for l in range(n // 2 + 1) if 2 * l + 1 <= n)
        tot += cj * num / (1 + y) ** n
    return tot


def Pm(t, L):
    return max(0, 1 - (max(L['M'] - t, 0) / (L['M'] - L['A'])) ** 2)


def Pp(t, L):
    return max(0, 1 - (max(t - L['M'], 0) / (L['Z'] - L['M'])) ** 2)


def g(r, L, far=True):
    t = r * r
    val = min(Pm(t, L), Pp(t, L)) if L['A'] <= t <= L['Z'] else mp.mpf(0)
    if mp.mpf('1.007') < r < L['Y']:
        val += z
    if mp.mpf('1.07') <= r <= mp.mpf('1.375'):
        val -= 2
    if r <= mp.mpf('0.91'):
        Lr = mp.mpf(37) / 2
    elif r <= mp.mpf('1.35'):
        Lr = mp.mpf(5) / 2 * (Pp(t / J, L) ** 2 + Pm(t / K, L) ** 2 + z * Pp((t - L['o']) / L['s'], L))
    elif not far:
        Lr = 0
    elif r <= mp.mpf('1.42'):
        Lr = 2
    elif r <= mp.mpf('1.44'):
        Lr = mp.mpf(3) / 2
    elif r <= mp.mpf('1.50'):
        W = Pp(t / H, L) ** 2
        Lr = (1 - z) * W + 2 * z
    else:
        Lr = z if t <= H * L['Y'] ** 2 else 0
    return val - Lr


def V(r):
    return r ** -12 - 2 * r ** -6


def S(r, far=True):
    return V(r) + sum(L['lam'] * g(r, L, far) for L in layers) - h(r)


h0 = mp.fsum(cj * (j + 4) for j, cj in enumerate(hcoef))  # y=0: l=0 term C(n,1)=n
price = 5 * mp.fsum(L['lam'] for L in layers)
print('h(0)/2 = %s  price = %s  cost = %s' % (mp.nstr(h0 / 2, 13), mp.nstr(price, 13), mp.nstr(h0 / 2 + price, 13)))
print('exact cost in record: 10256355944821585/2^50 = %s' % mp.nstr(mp.mpf(10256355944821585) / 2 ** 50, 13))


def scan(lo, hi, step, far=True):
    pts, r = [], mp.mpf(lo)
    while r <= hi:
        pts.append((r, S(r, far)))
        r += step
    return pts


for (lo, hi, st) in [('0.80', '0.95', '0.001'), ('0.95', '1.02', '0.00005'), ('1.02', '1.35', '0.0005'),
                     ('1.3505', '1.55', '0.0005'), ('1.55', '2.0', '0.001'), ('2.0', '3.0', '0.01')]:
    pts = scan(mp.mpf(lo), mp.mpf(hi), mp.mpf(st))
    rm, sm = min(pts, key=lambda x: x[1])
    print('r in [%s,%s] step %s: min S = %s at r = %s' % (lo, hi, st, mp.nstr(sm, 6), mp.nstr(rm, 6)))
# local minima below 1e-3 in [0.95,1.02]
pts = scan(mp.mpf('0.95'), mp.mpf('1.02'), mp.mpf('0.00002'))
loc = [(float(pts[i][0]), float(pts[i][1])) for i in range(1, len(pts) - 1)
       if pts[i][1] <= pts[i - 1][1] and pts[i][1] <= pts[i + 1][1] and pts[i][1] < 1e-4]
print('local minima of S below 1e-4 in [0.95,1.02]:', ', '.join('%.5f:%.2e' % x for x in loc))
# far zone: slack with and without the r > 1.35 charges, and the size of the charges
pts = scan(mp.mpf('1.3502'), mp.mpf('1.5116'), mp.mpf('0.0002'))
rm, sm = min(pts, key=lambda x: x[1])
print('far zone (1.35,1.5116]: min S with charges %s at r=%s' % (mp.nstr(sm, 6), mp.nstr(rm, 6)))
for r in ('1.3502', '1.375', '1.376', '1.42', '1.43', '1.45', '1.50', '1.51'):
    r = mp.mpf(r)
    print('  r=%s  S=%s  S(no far charges)=%s' % (mp.nstr(r, 5), mp.nstr(S(r), 6), mp.nstr(S(r, False), 6)))
