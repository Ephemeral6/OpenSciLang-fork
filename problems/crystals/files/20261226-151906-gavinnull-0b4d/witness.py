import sys
from fractions import Fraction as Fr
sys.path.insert(0, sys.argv[1])
import verify_dual as V
from flint import arb
R, D, r, w, h, b, a, lam = V.load(sys.argv[1] + '/cert-R14.json', Fr(9999, 10000))
V._init(R, D, r, w, h, b, a, lam, Fr(0))
for k in ['20.917', '20.9166']:
    g, dg = V.GdG(V.to_arb(Fr(k)))
    print('lam=0.9999 k =', k, ' F =', 1 + V._S['lam'] * g)
print('shell radii', [float(x) for x in r], 'weights', [float(x) for x in w])
iv = sorted((float(bj - h), float(bj)) for bj, aj in zip(b, a) if aj > 0)
gaps = []; cur = iv[0]
for s, t in iv[1:]:
    if s > cur[1] + 1e-12: gaps.append((cur[1], s))
    cur = (cur[0], max(cur[1], t))
print('ramp support', iv[0][0], '..', cur[1], ' gaps', [(round(x, 4), round(y, 4)) for x, y in gaps])
print('zero coef at b=14?', [(float(bj), aj) for bj, aj in zip(b, a) if bj > Fr(1397, 100)])
