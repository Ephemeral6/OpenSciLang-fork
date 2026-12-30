"""Numerical landscape of -2E on the N=3 small-gap region (numerical only).

x = (a, b, m, h1, h2, h3, p1x, p1y, p2x, p2y, p3x, p3y).
Region S3: 0.735 <= a <= b <= 2, 0 <= m <= a/2, h_j in [0.05, 1.35],
min_j h_j <= 0.54, all squared distances >= 0.735 (record 179a, N <= 3),
same-coset vectors outside Z u have squared length >= b (Bai's reduction).
Usage:
  python3 search3.py face T NPROC SEED     # max of -2E on the boundary of T*B_F
  python3 search3.py far RHO NPROC SEED    # max of -2E on S3 with rho(x) >= RHO
rho(x) = max_k |x_k - x0_k| / delta_k  (B_F = {rho <= 1}).
"""
import sys, numpy as np
import lay3
from scipy.optimize import differential_evolution, minimize

lay3.RC = 8.0
D0 = 0.971230848
X0 = np.array([D0 ** 2, 2 * D0 ** 2, 0.0, D0 / 2, D0 / 2, D0 / 2, .5, .5, .5, .5, .5, .5])
DELTA = None  # set from bf_box.json
S0 = 0.735


def load_box():
    import json
    global DELTA
    J = json.load(open('bf_box.json'))
    DELTA = np.array(J['delta'], float)
    return J


def energy(x, hmax=7.0):
    a, b, m, h1, h2, h3 = x[:6]
    P = [x[6:8], x[8:10], x[10:12]]
    lay = lay3.Layer(a, b, m)
    h = [h1, h2, h3]
    H = h1 + h2 + h3
    tot = lay.C0()
    nmax = int(hmax / H * 3) + 3
    msep = np.inf
    mb = np.inf
    for i in range(3):
        sig = np.zeros(2)
        eta = 0.0
        for n in range(1, nmax + 1):
            j = (i + n - 1) % 3
            sig = sig + P[j]
            eta += h[j]
            if n <= 6:
                v, mn = lay.C(sig % 1.0, eta, retmin=True)
                if n % 3 == 0:
                    mb = min(mb, mn)
                else:
                    msep = min(msep, mn)
            else:
                v = lay.C(sig % 1.0, eta)
            tot += (2.0 / 3.0) * v
        tot += (2.0 / 3.0) * np.pi / (lay.A * H * (eta + H / 6) ** 3)
    return tot, msep, mb


def rho(x):
    d = np.abs(x - X0)
    d[6:] = np.minimum(d[6:], 1 - d[6:])
    return np.max(d / DELTA)


def penalised(x, mode, par):
    a, b, m = x[:3]
    pen = 0.0
    pen += max(0.0, a - b) * 100 + max(0.0, m - a / 2) * 100
    pen += max(0.0, min(x[3:6]) - 0.54) * 100
    if mode == 'far':
        pen += max(0.0, par - rho(x)) * 10
    if pen > 0:
        return 40.0 + pen
    try:
        e, ms, mb = energy(x)
    except Exception:
        return 50.0
    pen += max(0.0, S0 - ms) * 1000 + max(0.0, b - mb) * 1000
    return -e + pen


def main():
    mode = sys.argv[1]
    par = float(sys.argv[2])
    nproc = int(sys.argv[3])
    seed = int(sys.argv[4])
    load_box()
    lo = np.array([0.735, 0.735, 0.0, 0.05, 0.05, 0.05] + [0.0] * 6)
    hi = np.array([2.0, 2.0, 1.0, 1.35, 1.35, 1.35] + [1.0] * 6)
    if mode == 'face':
        # maximise on {rho = T}: optimise inside T*B_F with each face pinned in turn
        best = []
        T = par
        ks = [int(t) for t in sys.argv[5].split(',')] if len(sys.argv) > 5 else range(12)
        for k in ks:
            for sgn in (-1, 1):
                l = np.maximum(X0 - T * DELTA, lo)
                u = np.minimum(X0 + T * DELTA, hi)
                l[6:] = X0[6:] - T * DELTA[6:]
                u[6:] = X0[6:] + T * DELTA[6:]
                val = X0[k] + sgn * T * DELTA[k]
                if val < lo[k] - 1e-12:
                    continue
                l[k] = u[k] = val
                bnds = list(zip(l, u))
                free = [i for i in range(12) if i != k]
                def f(y):
                    x = l.copy(); x[free] = y
                    return penalised(x, 'face', T)
                r = differential_evolution(f, [bnds[i] for i in free], seed=seed + k, popsize=12,
                                           maxiter=120, tol=1e-10, polish=False, workers=nproc,
                                           updating='deferred', init='sobol')
                r2 = minimize(f, r.x, method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-9, fatol=1e-11))
                y = r2.x if r2.fun < r.fun else r.x
                x = l.copy(); x[free] = y
                e, ms, mb = energy(x)
                print('face k=%2d sgn=%+d  -2E=%.7f  minsep=%.5f n3min-b=%.5f  x=%s' % (
                    k, sgn, e, ms, mb - x[1], np.array2string(x, precision=6, max_line_width=300)), flush=True)
                best.append((e, k, sgn))
        best.sort(reverse=True)
        print('FACE T=%g max -2E = %.7f (k=%d sgn=%+d)' % (T, best[0][0], best[0][1], best[0][2]))
    else:
        bnds = list(zip(lo, hi))
        f = lambda x: penalised(x, 'far', par)
        r = differential_evolution(f, bnds, seed=seed, popsize=24, maxiter=400, tol=1e-10,
                                   polish=False, workers=nproc, updating='deferred', init='sobol')
        r2 = minimize(f, r.x, method='Nelder-Mead', options=dict(maxiter=8000, xatol=1e-9, fatol=1e-11))
        x = r2.x if r2.fun < r.fun else r.x
        e, ms, mb = energy(x)
        print('FAR rho>=%g seed=%d: -2E=%.7f penalised=%.7f minsep=%.5f n3min-b=%.5f rho=%.3f' % (
            par, seed, e, min(r.fun, r2.fun), ms, mb - x[1], rho(x)))
        print('x=%s' % np.array2string(x, precision=7, max_line_width=300))


if __name__ == '__main__':
    main()
