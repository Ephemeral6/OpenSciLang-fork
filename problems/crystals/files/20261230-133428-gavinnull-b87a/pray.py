"""Numerics: B (pair-decoupled, K=1 LP penalty) and B_exc (one step >= tau/2 from +-g) along rays from FCC110."""
import numpy as np, sys
from plp import bound

D0 = 0.971230848
FCC = np.array([D0 ** 2, 2 * D0 ** 2, 0.0, 0.5, 0.5, 1.5 * D0])
B0 = np.array([[D0, 0, 1.5 * D0], [0, 2 ** .5 * D0, 1.5 * 2 ** .5 * D0], [0, 0, 1.5 * D0]])


def sighat(L):
    a, b, m, s1, s2, H = L; ux = a ** .5; vx = m / ux; vy = (b - m * m / a) ** .5
    Bm = np.array([[ux, vx, (s1 + 1) * ux + (s2 + 1) * vx], [0, vy, (s2 + 1) * vy], [0, 0, H]])
    sv = np.linalg.svd(Bm @ np.linalg.inv(B0), compute_uv=False)
    return np.abs(sv - 1).max()


seed = int(sys.argv[1]); tau2 = float(sys.argv[2])
rng = np.random.default_rng(seed)
dirs = []
if len(sys.argv) > 3:
    d = np.array([float(x) for x in sys.argv[3:9]]) - FCC; dirs.append(d / np.linalg.norm(d))
for k in range(3):
    d = rng.standard_normal(6); d[2] = abs(d[2]); dirs.append(d / np.linalg.norm(d))
for d in dirs:
    for t in (0.005, 0.01, 0.02, 0.04, 0.07):
        L = FCC + t * d
        r = bound(L, 1, iters=30)
        re = bound(L, 1, iters=30, excl=tau2)
        print('dir %s t=%.3f sig=%.4f  B=%.6f  Bexc=%.6f' % (np.round(d, 3).tolist(), t, sighat(L), r[0] if r else -1, re[0] if re else -1), flush=True)
