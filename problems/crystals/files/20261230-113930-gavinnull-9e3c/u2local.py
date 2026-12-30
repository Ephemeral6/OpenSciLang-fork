"""Numerical: bounded Nelder-Mead refinement of the U2 objective of searchN.py
(same objective, same region S3 minus N_F), started from a given point, with
the box bounds of S3 (in particular m >= 0) enforced.
Usage: python3 u2local.py X1 ... X12
"""
import sys, numpy as np
import search3, searchN
from scipy.optimize import minimize

search3.load_box()
x0 = np.array([float(t) for t in sys.argv[1:13]])
lo = np.array([0.735, 0.735, 0.0, 0.05, 0.05, 0.05] + [0.0] * 6)
hi = np.array([2.0, 2.0, 1.0, 1.35, 1.35, 1.35] + [1.0] * 6)
x0 = np.clip(x0, lo, hi)
f = lambda x: searchN.obj(x, 'U2')
best = x0
for it in range(4):  # restarts
    r = minimize(f, best, method='Nelder-Mead', bounds=list(zip(lo, hi)),
                 options=dict(maxiter=6000, xatol=1e-10, fatol=1e-12, adaptive=True))
    if r.fun <= f(best):
        best = r.x
    print('restart %d: U2=%.7f' % (it, -f(best)), flush=True)
x = best
e, ms, mb = search3.energy(x)
sg, ta = searchN.sig_tau(x)
print('U2local: obj=%.7f  -2E=%.7f  n3gain=%.6f  sigma_hat=%.5f tau_hat=%.5f nf_depth=%.4f minsep=%.5f n3min-b=%.5f rho=%.3f' % (
    -f(x), e, searchN.n3gain(x), sg, ta, searchN.nf_depth(x), ms, mb - x[1], search3.rho(x)))
print('x=%s' % np.array2string(x, precision=10, max_line_width=400))
