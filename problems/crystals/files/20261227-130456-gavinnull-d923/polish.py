"""Polish representative endpoints directly on the accurate (smooth-switch + continuum tail)
best-scale energy, central-difference gradient, BFGS. Usage: polish.py N R1 R2 out.json in*.json"""
import sys, json, numpy as np
sys.path.insert(0, '.')
from ljsearch import *
from scipy.optimize import minimize

N, R1, R2, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
rows = []
for f in sys.argv[5:]:
    rows += [r for r in json.load(open(f)) if r[0] is not None]
rows.sort(key=lambda r: r[0])

# representatives: distinct energy classes (search-stage smooth energy rounded to 1e-5), lowest first
reps, seen = [], {}
for r in rows:
    key = round(r[0], 5)
    seen[key] = seen.get(key, 0) + 1
    if seen[key] == 1 and r[0] < -8.6:
        reps.append(r)
print('classes below -8.6:', len(reps), flush=True)

def f(p):
    L, s = unpack(p, N)
    return best_scale_energy_smooth(L, s, R1, R2)

def jac(p, h=1e-6):
    g = np.zeros_like(p)
    for k in range(len(p)):
        d = np.zeros_like(p); d[k] = h
        g[k] = (f(p + d) - f(p - d)) / (2 * h)
    return g

res_all = []
for r in reps[:12]:
    L = np.array(r[2]); s = np.array(r[3])
    # normalise scale so nearest-neighbour distance ~1 (best-scale energy is scale invariant)
    A12, A6 = sums_smooth(L, s, 4, 9)
    a = (A12 / A6) ** (1 / 6)
    L = L / a
    p = pack(L, s)
    E0 = f(p)
    res = minimize(f, p, jac=jac, method='BFGS', options={'gtol': 1e-9, 'maxiter': 200})
    E1 = res.fun
    print('search %.9f count %d  start %.10f  polished %.10f  |g| %.1e' % (r[0], seen[round(r[0], 5)], E0, E1, np.abs(res.jac).max()), flush=True)
    Lp, sp = unpack(res.x, N)
    res_all.append(dict(search=r[0], count=seen[round(r[0], 5)], E0=E0, E=E1, L=Lp.tolist(), s=sp.tolist()))
json.dump(res_all, open(out, 'w'))
