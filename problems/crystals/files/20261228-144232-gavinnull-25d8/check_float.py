"""Dense floating-point check of a minorant family: min over k of lambda_min(P, G)."""
import numpy as np, sys, os
from common import *

jf = sys.argv[1]
RFIX = float(os.environ.get('RFIX', '8'))
N = int(os.environ.get('NG', '24'))
shrink = float(os.environ.get('SHRINK', '0'))
d, rho, AA, MAA, AB, MAB = family(jf, RFIX, shrink)
nn = lambda X: (np.linalg.norm(X, axis=1) < 1.2)[:, None, None] * np.eye(3)[None]
GAA, GAB = nn(AA), nn(AB)
print('delta', d['delta'], 'sdp t', d['t'], 'bonds', len(AA) + len(AB), flush=True)


def ratio(K, scaled=False):
    P = symbols(K, AA, MAA, AB, MAB); G = symbols(K, AA, GAA, AB, GAB)
    if scaled:
        for i, kv in enumerate(K):
            T = scaleT(np.linalg.norm(kv)); P[i] = T.conj().T @ P[i] @ T; G[i] = T.conj().T @ G[i] @ T
    L = np.linalg.cholesky(G)
    Li = np.linalg.inv(L)
    S = Li @ P @ np.conj(np.transpose(Li, (0, 2, 1)))
    return np.linalg.eigvalsh(S)[:, 0]

worst = (1e9, None)
pts = []
for i in range(N):
    for j in range(N):
        for l in range(N // 2 + 1):
            pts.append(Brec @ np.array([i / N - 0.5, j / N - 0.5, l / N]))
pts = np.array([p for p in pts if np.linalg.norm(p) > 0.5])
for c0 in range(0, len(pts), 500):
    r = ratio(pts[c0:c0 + 500])
    i = np.argmin(r)
    if r[i] < worst[0]:
        worst = (r[i], pts[c0 + i])
print('grid  min', worst[0], 'at', np.round(worst[1], 3), flush=True)
rng = np.random.default_rng(0)
dirs = rng.normal(size=(3000, 3)); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
for t in [1e-3, 0.05, 0.15, 0.3, 0.5, 0.8]:
    r = ratio(t * dirs, scaled=True)
    i = np.argmin(r)
    print('scaled t=%.3f min %.5f dir %s' % (t, r[i], np.round(dirs[i], 3)), flush=True)
# k=0 optical
Mo = MAB.sum(0); Go = GAB.sum(0)
print('optical k=0', np.linalg.eigvalsh(np.linalg.inv(np.linalg.cholesky(Go)) @ Mo @ np.linalg.inv(np.linalg.cholesky(Go)).T)[0])
