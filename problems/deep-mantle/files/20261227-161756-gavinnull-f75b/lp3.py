"""First-order L_inf LP on exact 1-km FD layer kernels; full-solver check of solutions."""
import json, sys
import numpy as np
from scipy.optimize import linprog
from anal import layer_int, R_CMB
from love import Model, love

OM = 2 * np.pi * 1.93227362 / 86400.0
raw = json.load(open('kern_fine.json'))
D = np.array([0.0] + [r[0] for r in raw]); IH = np.array([0.0] + [r[1] for r in raw]); IK = np.array([0.0] + [r[2] for r in raw])
idx = {int(d): i for i, d in enumerate(D)}
print('check I(100),I(391) h: %.6f %.6f k: %.6f %.6f' % (IH[idx[100]], IH[idx[391]], IK[idx[100]], IK[idx[391]]))
MASS = {}


def mi(a, b):
    key = (a, b)
    if key not in MASS:
        MASS[key] = (4 * np.pi * layer_int(R_CMB + a, R_CMB + b, 2) / 1e20, 8 * np.pi / 3 * layer_int(R_CMB + a, R_CMB + b, 4) / 1e33)
    return MASS[key]


def lp(H, step):
    e = list(range(100, H, step)) + [H]
    A = np.array([[IH[idx[b]] - IH[idx[a]], IK[idx[b]] - IK[idx[a]], *mi(a, b)] for a, b in zip(e[:-1], e[1:])]).T
    b = -np.array([IH[idx[100]], IK[idx[100]], *mi(0, 100)])
    n = A.shape[1]
    c = np.zeros(n + 1); c[-1] = 1
    Aub = np.vstack([np.hstack([np.eye(n), -np.ones((n, 1))]), np.hstack([-np.eye(n), -np.ones((n, 1))])])
    res = linprog(c, A_ub=Aub, b_ub=np.zeros(2 * n), A_eq=np.hstack([A, np.zeros((4, 1))]), b_eq=b,
                  bounds=[(None, None)] * n + [(0, None)], method='highs')
    return res.x[-1], e, res.x[:-1]


if __name__ == '__main__':
    for H in (391, 667, 1000, 1050):
        print('H=%d  t(5km)=%.6f t(2km)=%.6f t(1km)=%.6f' % (H, lp(H, 5)[0], lp(H, 2)[0], lp(H, 1)[0]))
    sys.stdout.flush()
    tv = [(H, lp(H, 1)[0]) for H in range(1000, 1101, 5)]
    for (h1, t1), (h2, t2) in zip(tv[:-1], tv[1:]):
        if (t1 - 1) * (t2 - 1) <= 0:
            lo, hi = h1, h2
            for H in range(lo, hi + 1):
                print('  H=%d t(1km)=%.6f' % (H, lp(H, 1)[0]))
    sys.stdout.flush()
    r0 = love(Model(), omega_si=OM)
    for H, step, a in ((1000, 1, 0.006), (1000, 5, 0.006)):
        t, e, x = lp(H, step)
        res = {}
        for s in (1, -1):
            sh = [(R_CMB, R_CMB + 100.0, 1 + s * a)] + [(R_CMB + u, R_CMB + v, 1 + s * a * xx) for u, v, xx in zip(e[:-1], e[1:], x)]
            res[s] = love(Model(sh, 'fv'), omega_si=OM)
        anti = [(res[1][k] - res[-1][k]) / 2 for k in ('h', 'k')]
        sym = [(res[1][k] + res[-1][k]) / 2 - r0[k] for k in ('h', 'k')]
        print('full check H=%d step=%d t=%.6f: antisym dh=%.3e dk=%.3e ; sym dh=%.3e dk=%.3e' % (H, step, t, anti[0], anti[1], sym[0], sym[1]))
        sys.stdout.flush()
