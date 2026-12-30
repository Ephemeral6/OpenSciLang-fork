"""Numerical: penalised pair-decoupled bound.
For x1+x2+x3 = 0 (pair vectors t1, t2-t1, -t2), P(f) = sum_n c_n (cos 2pi n.f + 1/2), c_n >= 0, gives sum P(x_i) >= 0, so
  -2E <= S + (2/3) sum_i [X+P](x_i) <= S + 2 max_f [X+P](f).
LP over c (cutting planes) to minimise max_f (X+P).
"""
import numpy as np, sys, itertools
from scipy.optimize import linprog, minimize
from pairdec import Lat, basis, fcc_params, D0


def nlist(K):
    out = []
    for n in itertools.product(range(-K, K + 1), repeat=3):
        if (sum(n) % 3) == 0:
            continue
        # one of +-n
        if n < tuple(-x for x in n):
            continue
        out.append(n)
    return np.array(out)


def Xf(L, F):
    return L.X(np.atleast_2d(F) @ L.B.T)


def solve(L, K=1, ngrid=24, iters=30, verbose=True):
    Ns = nlist(K)
    g = (np.arange(ngrid) + 0.5) / ngrid
    F = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
    xv = Xf(L, F)
    keep = xv > xv.max() - 3.0
    F, xv = F[keep], xv[keep]
    for it in range(iters):
        A = np.cos(2 * np.pi * F @ Ns.T) + 0.5  # (M, nN)
        # min z : xv + A c <= z ; vars [c, z]
        nN = len(Ns)
        cobj = np.zeros(nN + 1); cobj[-1] = 1
        Aub = np.hstack([A, -np.ones((len(F), 1))])
        res = linprog(cobj, A_ub=Aub, b_ub=-xv, bounds=[(0, 50)] * nN + [(None, None)], method='highs')
        c = res.x[:nN]; z = res.x[-1]
        fun = lambda f: -(Xf(L, f)[0] + (np.cos(2 * np.pi * Ns @ f) + 0.5) @ c)
        # local maxima search from top points
        vals = xv + A @ c
        idx = np.argsort(-vals)[:20]
        rng = np.random.default_rng(it)
        starts = list(F[idx]) + list(rng.random((40, 3)))
        newp = []; best = -np.inf
        for s in starts:
            r = minimize(fun, s, method='Nelder-Mead', options={'xatol': 1e-8, 'fatol': 1e-11, 'maxiter': 3000})
            v = -r.fun
            best = max(best, v)
            if v > z + 1e-7:
                newp.append(r.x % 1)
        if verbose:
            print('it %d: LP z=%.6f  true max=%.6f  nonzero c: %s' % (it, z, best, {tuple(n): round(x, 4) for n, x in zip(Ns, c) if x > 1e-6}))
        if not newp:
            break
        newp = np.array(newp)
        F = np.vstack([F, newp]); xv = np.concatenate([xv, Xf(L, newp)])
    return z, best, c, Ns


if __name__ == '__main__':
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    L = Lat(basis(*fcc_params()))
    S = L.S()
    z, best, c, Ns = solve(L, K)
    print('S=%.6f  X(g)=%.6f  D_P = S+2max = %.6f  (FCC -2E 17.220431)' % (S, Xf(L, [1 / 3, 1 / 3, 1 / 3])[0], S + 2 * best))
