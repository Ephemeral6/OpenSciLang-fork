import sys
sys.path.insert(0, sys.argv[1])
import numpy as np
from sim import abm, gl_implicit, f_err, e0, T_paper, k, p

ex = (1 - p) / 2
print("per-component T (V_i=e_i^2/2):", [(0.5 * e * e) ** ex / (k * (1 - p)) for e in e0])
es = np.array([0.5 - 0.1, 1.6 - 0.6, 1.9 - 0.9])
print("sync-error injection H=%.2f T=%.4f" % ((es ** 2).sum(), (es ** 2).sum() ** ex / (k * (1 - p))))
for a in (0.96, 0.9):
    T = T_paper(a)
    for name, (t, y) in (("ABM h=0.001", abm(f_err, e0, a, 0.001, 30.0)),
                         ("GL h=0.0025", gl_implicit(e0, a, 0.0025, 30.0))):
        idx = [int(np.argmin(np.abs(t - s))) for s in (T, 10, 20, 30)]
        print("alpha=%.2f %s e3 at T,10,20,30:" % (a, name), ["%.6f" % y[i, 2] for i in idx],
              "e(T)=", ["%.6f" % v for v in y[idx[0]]])
