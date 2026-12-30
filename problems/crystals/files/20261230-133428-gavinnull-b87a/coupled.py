"""Numerics: true coupled max over (t1,t2) for a given lattice L (fractional coords), vs decoupled bounds.
-2E = S + (2/3)[X(f1) + X(f2 - f1) + X(-f2)], steps with gaps h_i in (0,1.35], one gap <= 0.54."""
import numpy as np, sys, ctypes as C
from scipy.optimize import minimize
from plp import lib, ptr, bound, HMAX, HSG, SEP


def X(f):
    mq = C.c_double()
    v = lib.xval(ptr(np.ascontiguousarray(f, float)), C.byref(mq))
    return v, mq.value


def coupled(L, nstart=300, seed=0):
    L = np.array(L, float); lib.set_lat(ptr(L)); S = lib.sval(); H = L[5]
    rng = np.random.default_rng(seed)

    def val(y):
        f1 = y[:3]; f2 = y[3:]
        h1 = f1[2] * H; h2 = (f2[2] - f1[2]) * H; h3 = H - f2[2] * H
        hs = [h1, h2, h3]
        if min(hs) <= 0 or max(hs) > HMAX or min(hs) > HSG:
            return -1e3
        tot = S
        for f in (f1, f2 - f1, -f2):
            x, mq = X(f)
            if mq < SEP:
                return -1e3
            tot += (2 / 3) * x
        return tot
    best = (-1e9, None)
    cand = []
    for s in range(nstart):
        y = rng.random(6)
        if y[5] < y[2]:
            y[2], y[5] = y[5], y[2]
        v = val(y)
        if v > -1e2:
            cand.append((v, y))
    cand.sort(key=lambda t: -t[0])
    for v, y in cand[:15]:
        r = minimize(lambda z: -val(z), y, method='Nelder-Mead', options={'xatol': 1e-8, 'fatol': 1e-10, 'maxiter': 6000})
        if -r.fun > best[0]:
            best = (-r.fun, r.x)
    return best


if __name__ == '__main__':
    L = [float(x) for x in sys.argv[1:7]]
    v, y = coupled(L, nstart=int(sys.argv[7]) if len(sys.argv) > 7 else 3000)
    print('coupled max -2E = %.6f at f1=%s f2=%s' % (v, np.round(y[:3], 5), np.round(y[3:], 5)))
    r = bound(L, 1)
    print('K=1 decoupled bound B = %.6f' % r[0])
