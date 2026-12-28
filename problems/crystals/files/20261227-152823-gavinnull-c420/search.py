"""Adversarial float searches for Theorem 1 (fixed geometry) and Theorem 2 (separately optimised scale)."""
import itertools, sys
import numpy as np
from scipy.optimize import minimize
import fast

LSTAR = 0.5618072330542515
rng = np.random.default_rng(12345)


def patterns(nmax):
    seen = set()
    for n in range(1, nmax + 1):
        for eps in itertools.product((1, -1), repeat=n):
            if eps[0] != 1:
                continue  # reflection
            if n % 2 == 0 and all(eps[i] != eps[(i + 1) % n] for i in range(n)):
                continue  # already alternating
            key = min(tuple(eps[(i + r) % n] for i in range(n)) for r in range(n))
            # also skip patterns that are repeats of shorter period
            if key in seen:
                continue
            seen.add(key)
            yield n, eps


def thm1(lower, nmax, starts):
    best = []
    for n, eps in patterns(nmax):
        def obj(x):
            return fast.seq_diff(x[0], eps, list(x[1:])) * 1e6
        bnds = [(0.96, 0.99)] + [(lower, lower + 1.0)] * n
        cands = [np.array([0.96] + [lower] * n)]
        for _ in range(starts):
            cands.append(np.array([rng.uniform(0.96, 0.99)] + list(lower + rng.exponential(0.05, n))))
        res = []
        for x0 in cands:
            x0 = np.clip(x0, [b[0] for b in bnds], [b[1] for b in bnds])
            r = minimize(obj, x0, method='L-BFGS-B', bounds=bnds)
            res.append((r.fun, list(np.round(r.x, 7))))
            res.append((obj(x0), list(np.round(x0, 7))))
        f, x = min(res)
        best.append((f, n, eps, x))
    best.sort()
    return best


def thm2(nmax, starts, ratio, a=0.96, bmax=0.6):
    out = []
    for n, eps in patterns(nmax):
        def obj(x):
            b = x[0]; hs = [b * (1 + (ratio - 1) * s) for s in x[1:]]
            return (fast.eopt(a, eps, hs) - fast.eopt(a, eps, hs, alt=True)) * 1e6
        bnds = [(0.54, bmax)] + [(0.0, 1.0)] * n
        cands = [np.array([0.54] + [0.0] * n), np.array([0.54] + [1.0] * n)]
        for _ in range(starts):
            cands.append(np.array([rng.uniform(0.54, bmax)] + list(rng.uniform(0, 1, n))))
        res = []
        for x0 in cands:
            r = minimize(obj, x0, method='L-BFGS-B', bounds=bnds, options={'maxiter': 60})
            res.append((r.fun, list(np.round(r.x, 5))))
            res.append((obj(x0), list(np.round(x0, 5))))
        f, x = min(res)
        out.append((f, n, eps, x))
    out.sort()
    return out


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 't1':
        for lower, tag in ((LSTAR, 'h_i >= L*'), (LSTAR - 1e-4, 'NEGATIVE CONTROL h_i >= L*-1e-4')):
            b = thm1(lower, int(sys.argv[2]), int(sys.argv[3]))
            print('Theorem 1 search,', tag, ': patterns', len(b))
            for f, n, eps, x in b[:6]:
                print('  min diff (1e-6 per atom) %.6e  n=%d eps=%s x=%s' % (f, n, eps, x))
            print('  min over patterns other than all-same:', min(f for f, n, eps, x in b if len(set(eps)) > 1))
    else:
        for ratio, tag in ((1.1, 'ratio<=1.1'), (2.0, 'EXPLORATORY ratio<=2')):
            b = thm2(int(sys.argv[2]), int(sys.argv[3]), ratio)
            print('Theorem 2 search,', tag, ': patterns', len(b))
            for f, n, eps, x in b[:6]:
                print('  min E_opt(orig)-E_opt(alt) (1e-6) %.6e n=%d eps=%s x=%s' % (f, n, eps, x))
        sys.stdout.flush()
