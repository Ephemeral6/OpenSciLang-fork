# Non-rigorous numerical search for 10 unit vectors in R^3 with all pairwise
# dots in [0.469,0.530] U [-1,-0.104].  Batched projected gradient descent with
# Adam on P = sum over pairs dist(t, S)^2.  Numerical evidence only.
# Usage: python -I search10.py N_STARTS ITERS SEED [N_POINTS]
import sys
import numpy as np

import os
A, B, C = [float(x) for x in os.environ.get('WIN', '0.469,0.530,-0.104').split(',')]
ns, iters, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
npts = int(sys.argv[4]) if len(sys.argv) > 4 else 10
rng = np.random.default_rng(seed)
iu = np.triu_indices(npts, 1)

def penalty_grad_t(t):
    d = np.zeros_like(t)
    hi = t > B
    d[hi] = t[hi] - B
    gap = (t > C) & (t < A)
    mid = 0.5 * (A + C)
    lo_side = gap & (t <= mid)
    up_side = gap & (t > mid)
    d[lo_side] = t[lo_side] - C
    d[up_side] = t[up_side] - A
    return d * d, 2 * d, np.abs(d)

def run(X, iters, lr=0.02):
    m = np.zeros_like(X); v = np.zeros_like(X)
    b1, b2, eps = 0.9, 0.999, 1e-12
    for k in range(1, iters + 1):
        U = X / np.linalg.norm(X, axis=2, keepdims=True)
        G = U @ U.transpose(0, 2, 1)
        p, g, _ = penalty_grad_t(G)
        np.einsum('bii->bi', g)[:] = 0
        gU = g @ U   # gradient of the unordered-pair sum P
        r = np.linalg.norm(X, axis=2, keepdims=True)
        gX = (gU - np.sum(gU * U, axis=2, keepdims=True) * U) / r
        m = b1 * m + (1 - b1) * gX; v = b2 * v + (1 - b2) * gX * gX
        step = lr * (m / (1 - b1 ** k)) / (np.sqrt(v / (1 - b2 ** k)) + eps)
        if k > iters // 2:
            step *= 0.1
        X = X - step
        X = X / np.linalg.norm(X, axis=2, keepdims=True)
    U = X
    G = U @ U.transpose(0, 2, 1)
    t = G[:, iu[0], iu[1]]
    p, _, ad = penalty_grad_t(t)
    return X, p.sum(axis=1), ad.max(axis=1)

best = None
batch = 4096
allp = []; allm = []
done = 0
while done < ns:
    nb = min(batch, ns - done)
    X = rng.normal(size=(nb, npts, 3))
    X, P, M = run(X, iters)
    allp.append(P); allm.append(M)
    i = int(np.argmin(M))
    if best is None or M[i] < best[0]:
        best = (M[i], P[i], X[i].copy())
    done += nb
allp = np.concatenate(allp); allm = np.concatenate(allm)
print(f"window dots [{A},{B}] U [-1,{C}] npts={npts} starts={ns} iters={iters} seed={seed}")
print("min total penalty %.3e, min max-violation %.3e" % (allp.min(), allm.min()))
print("starts with max-violation < 1e-9:", int((allm < 1e-9).sum()), " < 1e-4:", int((allm < 1e-4).sum()), " < 1e-3:", int((allm < 1e-3).sum()))
U = best[2]
G = U @ U.T
t = G[iu]
ang = np.degrees(np.arccos(np.clip(t, -1, 1)))
print("best config: positive dots %d, angle extremes near [%.4f, %.4f], min far %.4f" % (
    (t > 0).sum(), ang[t > 0].min() if (t > 0).any() else -1, ang[t > 0].max() if (t > 0).any() else -1, ang[t < 0].min()))
