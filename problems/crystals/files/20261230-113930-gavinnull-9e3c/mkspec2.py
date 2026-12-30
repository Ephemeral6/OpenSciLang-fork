"""Numerical helper: rational spec for cert_obs2.py from a searchN output.
x is pushed away from x0 by FACTOR (so that it lies strictly outside N_F),
rounded to 7 decimals; z3 and z2 are float maximisers of the n=3 and n=2
layer sums under that layer's own constraints (>= b, resp. >= the point's
own minimum squared distance)."""
import sys, json, numpy as np
from fractions import Fraction as F
import lay3, search3, searchN
from scipy.optimize import minimize

fn, factor, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
for line in open(fn):
    if line.startswith('x=['):
        x = np.array([float(t) for t in line[3:].split(']')[0].split()])
search3.load_box()
x = search3.X0 + factor * (x - search3.X0)
x = np.round(x, 7)
x[2] = max(x[2], 0.0)
e, ms, mb = search3.energy(x)
a, b, m = x[:3]
h = x[3:6]
lay = lay3.Layer(a, b, m)
g = np.arange(64) / 64
Z = np.stack(np.meshgrid(g, g, indexing='ij'), -1).reshape(-1, 2)


def lmax(L, smin):
    v, mn = lay.C(Z, L, retmin=True)
    v = np.where(mn >= smin + 1e-6, v, -np.inf)
    best = (-np.inf, None)
    for i in np.argsort(-v)[:8]:
        f = lambda z: -lay.C(z, L) + 1e4 * max(0.0, smin + 1e-6 - lay.C(z, L, retmin=True)[1])
        r = minimize(f, Z[i], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13))
        vv, mm = lay.C(r.x, L, retmin=True)
        if mm >= smin + 1e-7 and vv > best[0]:
            best = (vv, r.x % 1)
    return best


z3 = lmax(h.sum(), b)
z2 = [lmax(h[i] + h[(i + 1) % 3], ms) for i in range(3)]
print('x =', x, ' -2E = %.7f minsep %.6f  sig/tau %s depth %.4f' % (e, ms, searchN.sig_tau(x), searchN.nf_depth(x)))
print('z3', z3, 'z2', z2)
fr = lambda t: str(F('%.7f' % t))
spec = dict(name='%s factor %g' % (fn, factor), a=fr(a), b=fr(b), m=fr(m), h=[fr(t) for t in h],
            p=[[fr(x[6 + 2 * j]), fr(x[7 + 2 * j])] for j in range(3)],
            z3=[str(F('%.6f' % t)) for t in z3[1]], z2=[[str(F('%.6f' % t)) for t in zz[1]] for zz in z2])
json.dump(spec, open(out, 'w'), indent=1)
print(json.dumps(spec))
