"""Supplementary checks.
  python extra.py mp      more B(0.96,l) values, Newton root at 45 digits, B at the binary64 search height,
                          B(a,l0) on 61 side lengths (8 processes)
  python extra.py t2 B    Theorem 2 search with b=B fixed: a=0.96, h_i=b(1+0.1 s_i), s_i in [0,1], period <= 6"""
import sys
from multiprocessing import Pool
import mpmath as mp
import numpy as np
from scipy.optimize import minimize
import lj, fast
from search import patterns, LSTAR

P = lambda x, n=15: mp.nstr(x, n)
a0 = mp.mpf('0.96')


def root():
    l = mp.mpf('0.561807233054251')
    for _ in range(4):  # Newton, derivative sum_k c_k k G'(k l)
        s = mp.mpf(0); k = 2
        while True:
            c = (1 if k % 2 == 0 else 0) - (1 if k % 3 == 0 else 0)
            if c:
                d = k * lj.Gz(a0, k * l); s += c * d
                if abs(d) < mp.mpf(10) ** -42:
                    break
            k += 1
        l = l - lj.B(a0, l) / s
    return l, s


def Bat(args):
    i, l = args
    return i, lj.B(a0 + mp.mpf('0.0005') * i, mp.mpf(l))


if __name__ == '__main__':
    if sys.argv[1] == 'mp':
        print('== B(0.96,l) at further heights ==')
        for ls in ('0.5619', '0.8'):
            print(ls, P(lj.B(a0, mp.mpf(ls)), 15))
        l, s = root()
        print('Newton root l0 =', P(l, 40), ' slope', P(s, 6), ' B(l0)=', P(lj.B(a0, l), 5))
        hb = mp.mpf(float(LSTAR))  # exact binary64 value used by search.py
        print('search height binary64 =', P(hb, 25), ' h-l0 =', P(hb - l, 5), ' B =', P(lj.B(a0, hb), 6))
        with Pool(8) as pool:
            vals = sorted(pool.map(Bat, [(i, P(l, 42)) for i in range(61)]))
        v = [x for _, x in vals]
        print('== B(a,l0), 61 side lengths a = 0.96 + 0.0005 i ==')
        print('a=0.96:', P(v[0], 5), ' min over a>0.96:', P(min(v[1:]), 6),
              ' increasing:', all(v[i] < v[i + 1] for i in range(60)))
    else:
        b = float(sys.argv[2])
        rng = np.random.default_rng(2024)
        best = None
        for n, eps in patterns(6):
            def obj(x):
                hs = list(b * (1 + 0.1 * np.asarray(x)))
                return (fast.eopt(0.96, eps, hs) - fast.eopt(0.96, eps, hs, alt=True)) * 1e6
            cands = [np.zeros(n), np.ones(n)] + [rng.uniform(0, 1, n) for _ in range(3)]
            for x0 in cands:
                r = minimize(obj, x0, method='L-BFGS-B', bounds=[(0, 1)] * n, options={'maxiter': 60})
                for f, x in ((r.fun, r.x), (obj(x0), x0)):
                    if best is None or f < best[0]:
                        best = (f, eps, np.round(x, 4))
        print('b %.4f  min diff (1e-6) %.6e  eps=%s s=%s' % (b, best[0], best[1], [float(t) for t in best[2]]))
