#!/usr/bin/env python3
"""Explicit configurations showing the limit of the single-atom argument.

For spacing a we look for a finite set Q (atom 1 at 0, atom 2 at (a,0,0), all
pairwise distances >= a) with  e1 = sum_{x in Q, x != 0} V(|x|)  as low as possible.
If e1 <= -1, no argument that uses only "e1 <= -1 and all distances >= a" can exclude a.

  python3 limit.py search A SEED OUT.json   # numpy/scipy, heuristic
  python3 limit.py check OUT.json ...        # exact rational check (standard library)
"""
import sys, json
from fractions import Fraction as Fr

def search(a, seed, out, Rfree=3.6):
    import numpy as np
    from scipy.optimize import minimize
    rng = np.random.default_rng(seed)
    # start: FCC with nearest-neighbour distance d0, centre at origin
    d0 = [a * 1.02, 0.80, 0.90, 0.97][seed % 4]
    n = int(Rfree / d0 * 1.5) + 2
    rng_i = np.arange(-n, n + 1)
    I, J, K = np.meshgrid(rng_i, rng_i, rng_i, indexing='ij')
    P = np.stack([I, J, K], -1).reshape(-1, 3)
    P = P[(P.sum(1) % 2) == 0] * (d0 / np.sqrt(2))
    P = P[(np.linalg.norm(P, axis=1) < Rfree) & (np.linalg.norm(P, axis=1) > 1e-9)]
    P = P + rng.normal(scale=0.03, size=P.shape)
    x2 = np.array([a, 0, 0])
    # drop points too close to atom 2 / origin
    P = P[(np.linalg.norm(P - x2, axis=1) > 0.6 * a) & (np.linalg.norm(P, axis=1) > 0.6 * a)]
    m = len(P)
    iu = np.triu_indices(m, 1)

    def fun(z, kappa, tgt):
        X = z.reshape(-1, 3)
        r2 = (X * X).sum(1)
        e = (r2**-6 - 2 * r2**-3).sum()
        g = ((-6 * r2**-7 + 6 * r2**-4)[:, None] * 2 * X)
        # penalties: pairs, origin, atom 2
        D = X[:, None, :] - X[None, :, :]
        d2 = (D * D).sum(-1)
        np.fill_diagonal(d2, 1e9)
        v = np.maximum(0, tgt * tgt - d2)
        e += kappa * 0.5 * (v * v).sum()
        g += kappa * (-4) * ((v)[:, :, None] * D).sum(1)
        for c in (np.zeros(3), x2):
            Y = X - c; y2 = (Y * Y).sum(1); w = np.maximum(0, tgt * tgt - y2)
            e += kappa * (w * w).sum(); g += kappa * (-4) * w[:, None] * Y
        return e, g.ravel()

    z = P.ravel()
    for kappa in [1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7]:
        res = minimize(fun, z, args=(kappa, a * (1 + 2e-6)), jac=True, method='L-BFGS-B',
                       options=dict(maxiter=1500, maxcor=30))
        z = res.x
    X = z.reshape(-1, 3)
    r = np.linalg.norm(X, axis=1)
    D = np.linalg.norm(X[:, None] - X[None], axis=-1); np.fill_diagonal(D, 9)
    print('a', a, 'seed', seed, 'm', m, 'e1(float, incl atom2)',
          (r**-12 - 2 * r**-6).sum() + a**-12 - 2 * a**-6,
          'min pair', D.min() / a, 'min |x|', r.min() / a, 'min |x-x2|', np.linalg.norm(X - x2, axis=1).min() / a,
          flush=True)
    q = 2**30
    pts = [[int(round(c * q)) for c in p] for p in X]
    json.dump(dict(a=str(Fr(a).limit_denominator(10**6)), scale=q, points=pts), open(out, 'w'))

def check(fn):
    d = json.load(open(fn)); a = Fr(d['a']); q = d['scale']
    pts = [tuple(Fr(c, q) for c in p) for p in d['points']]
    x2 = (a, Fr(0), Fr(0))
    allp = [(Fr(0),) * 3, x2] + pts
    a2 = a * a
    def dd(p, s): return sum((p[i] - s[i])**2 for i in range(3))
    # exact separation check
    mins = None
    for i in range(len(allp)):
        for j in range(i + 1, len(allp)):
            v = dd(allp[i], allp[j])
            mins = v if mins is None else min(mins, v)
            assert v >= a2, ('separation', i, j)
    e1 = Fr(0)
    for p in allp[1:]:
        u = 1 / dd(p, allp[0])
        e1 += u**6 - 2 * u**3
    print(fn, 'a =', a, '=', float(a), 'points', len(allp), 'min dist^2/a^2 =', float(mins / a2),
          'e1 (exact) =', float(e1), ' e1 <= -1:', e1 <= -1)

if __name__ == '__main__':
    if sys.argv[1] == 'search': search(float(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else:
        for f in sys.argv[2:]: check(f)
