"""Numerics: Nelder-Mead climb of the K=1 LP-penalised decoupled bound B(L) over Bai lattice params.
usage: pclimb.py seed mode [args]; mode 'fcc' starts at FCC110 + random perturbation of size eps, mode 'pt' at given L."""
import numpy as np, sys
from scipy.optimize import minimize
from plp import bound

FCC = np.array([0.943289, 1.886578, 0.0, 0.5, 0.5, 1.456846])


def valid(L):
    a, b, m, s1, s2, H = L
    if not (0.735 <= a <= b <= 2 and 0 <= m <= a / 2 and 0.3 < H <= 4.05):
        return False
    ux = a ** .5; vx = m / ux; vy = (b - m * m / a) ** .5
    sc = min((k * (s1 * ux + s2 * vx) + i * ux + j * vx) ** 2 + (k * s2 * vy + j * vy) ** 2 + (k * H) ** 2
             for k in (1, 2) for i in range(-4, 5) for j in range(-4, 5))
    return sc >= b


def B(L):
    if not valid(L):
        return -50.0
    r = bound(L, 1, iters=25)
    return -50.0 if r is None else r[0]


seed = int(sys.argv[1]); mode = sys.argv[2]
rng = np.random.default_rng(seed)
if mode == 'fcc':
    eps = float(sys.argv[3])
    L0 = FCC + eps * rng.standard_normal(6) * np.array([1, 1, 0.5, 1, 1, 1])
    L0[2] = abs(L0[2])
else:
    L0 = np.array([float(x) for x in sys.argv[3:9]])
b0 = B(L0)
r = minimize(lambda L: -B(L), L0, method='Nelder-Mead',
             options={'initial_simplex': np.vstack([L0] + [L0 + 0.02 * np.eye(6)[k] for k in range(6)]), 'maxfev': 400, 'xatol': 1e-4, 'fatol': 1e-6})
print('start %s B=%.5f -> %s B=%.6f' % (np.round(L0, 5).tolist(), b0, np.round(r.x, 6).tolist(), -r.fun), flush=True)
