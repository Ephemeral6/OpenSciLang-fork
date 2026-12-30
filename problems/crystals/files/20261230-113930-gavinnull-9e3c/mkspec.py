"""Build a rational spec for cert_obs2.py from a face-search output line
(numerical helper): rounds x to 7 decimals and finds the float maximiser of
the n=3 (same-coset) layer sum C(., H) under |z - y|^2 + H^2 >= b."""
import sys, re, json, numpy as np
from fractions import Fraction as F
import lay3
from scipy.optimize import minimize

fn, k, sgn, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
for line in open(fn):
    if line.startswith('face k=%2d sgn=%s' % (k, sgn)):
        xs = line.split('x=[')[1].split(']')[0]
        x = np.array([float(t) for t in xs.split()])
x = np.round(x, 7)
x[2] = max(x[2], 0.0)
a, b, m = x[:3]
H = x[3:6].sum()
lay = lay3.Layer(a, b, m)
g = np.arange(64) / 64
Z = np.stack(np.meshgrid(g, g, indexing='ij'), -1).reshape(-1, 2)
v, mn = lay.C(Z, H, retmin=True)
v = np.where(mn >= b, v, -np.inf)
best = None
for i in np.argsort(-v)[:8]:
    r = minimize(lambda z: -lay.C(z, H), Z[i], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13))
    if best is None or -r.fun > best[0]:
        best = (-r.fun, r.x % 1)
z3 = np.round(best[1], 6)
s = (x[6:8] + x[8:10] + x[10:12]) % 1
print('G =', x, ' H^2-b =', H * H - b, ' n3 max %.7f at %s ; actual %.7f at %s' % (best[0], z3, lay.C(s, H), s))
fr = lambda t: str(F(repr(float(t))).limit_denominator(10 ** 9)) if False else str(F('%.7f' % t))
spec = dict(name='%s k=%d sgn=%s' % (fn, k, sgn), a=fr(a), b=fr(b), m=fr(m), h=[fr(t) for t in x[3:6]],
            p=[[fr(x[6 + 2 * j]), fr(x[7 + 2 * j])] for j in range(3)], z3=[str(F('%.6f' % t)) for t in z3])
json.dump(spec, open(out, 'w'), indent=1)
print(json.dumps(spec))
