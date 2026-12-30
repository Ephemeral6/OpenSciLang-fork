"""Numerical minimum of E over 3-layer cyclic stacks with gap h_0 fixed outside
[0.62, 0.90] (the k >= 1 case of record 2f9c, evidence 2, where the proved bound is
E > -(8.571 + 2*8.614)/3 = -8.599667).  Floating point, not a proof.
Free: plane lattice (a, b, c), the three in-plane steps p_j, gaps h_1, h_2, restricted
to the class of 2f9c (reduced P with a >= 0.72, b <= 2; gaps in [0.54, 1.35]).
Starts: 9R / FCC / mixed / square-lattice step patterns, and random starts.
usage: python n3region.py NPROC
"""
import sys, math
import numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool
from n3checks import Plane, score_stack


def E_of(x, h0):
    """energy inside the class of 2f9c (reduced P, a >= 0.72, b <= 2, gaps in [0.54, 1.35]);
    returns 1e3 outside it"""
    a, b, c = x[:3]
    if not (0.72 <= a <= b <= c <= a + b and b <= 2.0):
        return 1e3
    h = np.array([h0, x[9], x[10]])
    if h.min() < 0.54 or h.max() > 1.35:
        return 1e3
    pl = Plane(a, b, c)
    p = [x[3 + 2 * j] * pl.u + x[4 + 2 * j] * pl.v for j in range(3)]
    return -score_stack(pl, p, h)


def job(arg):
    h0, pat, seed = arg
    rng = np.random.default_rng(seed)
    a = 0.943 * (1 + 0.01 * rng.normal())
    f = {'pp-p': [1/3, 1/3, 1/3, 1/3, -1/3, -1/3], 'ppp': [1/3] * 6, 'p-p0': [1/3, 1/3, -1/3, -1/3, 0, 0],
         'sq': [0.5, 0.5, 0.5, 0.5, 0, 0], 'rand': [0] * 6}[pat]
    hh = 0.687 if pat == 'sq' else 0.79
    x0 = np.array([a, a * 1.001, a * 1.002] + f + [hh, hh]) + 0.01 * rng.normal(size=11) * (seed % 2)
    if pat == 'sq':
        x0[:3] = [a, a * 1.001, 2 * a]
    x0[:3] = np.sort(x0[:3])                     # feasible start
    if pat == 'rand':
        a, b = np.sort(rng.uniform(0.75, 1.3, 2)); c = rng.uniform(b, a + b)
        x0 = np.concatenate([[a, b, c], rng.uniform(0, 1, 6), rng.uniform(0.6, 1.0, 2)])
    best = None
    for it in range(4):
        r = minimize(E_of, x0, args=(h0,), method='Nelder-Mead',
                     options=dict(maxfev=4000, xatol=1e-8, fatol=1e-11, adaptive=True))
        x0 = r.x
        if best is None or r.fun < best.fun - 1e-10:
            best = r
        else:
            break
    return h0, pat, seed, best.fun, best.x.tolist()


if __name__ == '__main__':
    NP = int(sys.argv[1])
    jobs = [(h0, pat, s) for h0 in (0.54, 0.58, 0.62, 0.90, 0.95, 1.05, 1.2, 1.35)
            for pat in ('pp-p', 'ppp', 'p-p0', 'sq') for s in (0, 1)] + \
           [(h0, 'rand', s) for h0 in (0.54, 0.62, 0.90, 1.0) for s in range(2, 6)]
    with Pool(NP) as pool:
        res = pool.map(job, jobs, chunksize=1)
    print('h0     pattern seed  min E          a,b,c / h1,h2')
    best = {}
    for h0, pat, s, e, x in res:
        print('%.2f  %-5s  %d   %.7f   %s / %s' % (h0, pat, s, e, np.round(x[:3], 4).tolist(), np.round(x[9:], 4).tolist()))
        best[h0] = min(best.get(h0, 9), e)
    print('lowest E for each fixed h0:', {k: round(v, 6) for k, v in sorted(best.items())})
    print('overall lowest with one gap outside [0.62,0.90]: %.6f  (2f9c proved bound: E > -8.599667)' % min(best.values()))
