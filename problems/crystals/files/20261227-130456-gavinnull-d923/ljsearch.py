#!/usr/bin/env python3
"""Independent multi-start search for periodic LJ arrangements with N atoms per cell.

V(r) = r^-12 - 2 r^-6, each unordered pair counted once, energy per atom.
Search stage: shifted-force truncation at rc_s (smooth), L-BFGS with analytic gradient
over lower-triangular lattice (6 params) + fractional coords of atoms 1..N-1.
Refine stage: plain V with direct lattice sum to rc_f plus analytic continuum tail, then
best-scale energy E* = -A6^2/A12 (A_p = per-atom sum of r^-p over pairs).
Usage: ljsearch.py N nstarts seed outfile [B]   (B = density-scaled starts, default A)
"""
import sys, json
import numpy as np
from scipy.optimize import minimize


def lll_reduce(B, delta=0.75):
    B = B.copy()
    n = 3
    def gs(B):
        Q = np.zeros_like(B); mu = np.zeros((n, n))
        for i in range(n):
            v = B[i].copy()
            for j in range(i):
                mu[i, j] = B[i] @ Q[j] / (Q[j] @ Q[j])
                v -= mu[i, j] * Q[j]
            Q[i] = v
        return Q, mu
    k = 1
    it = 0
    while k < n and it < 1000:
        it += 1
        Q, mu = gs(B)
        for j in range(k - 1, -1, -1):
            q = np.round(mu[k, j])
            if q != 0:
                B[k] -= q * B[j]
                Q, mu = gs(B)
        if Q[k] @ Q[k] >= (delta - mu[k, k - 1] ** 2) * (Q[k - 1] @ Q[k - 1]):
            k += 1
        else:
            B[[k, k - 1]] = B[[k - 1, k]]
            k = max(k - 1, 1)
    return B


def to_lower(Lrows):
    """Rotate lattice (rows) to lower-triangular form with positive diagonal."""
    Q, R = np.linalg.qr(Lrows.T)
    Lt = R.T  # Lrows = Lt @ Q.T
    S = np.diag(np.sign(np.diag(Lt)))
    Lt = Lt @ S
    if np.linalg.det(Lt) < 0:
        Lt[:, 2] *= -1  # reflection is harmless for energy
        Lt = Lt * 1.0
    return Lt


def images(L, rc, cap=40000):
    Linv = np.linalg.inv(L)
    # |x L| < rc  ->  |x_i| <= rc * ||Linv[:, i]||
    nmax = np.ceil(rc * np.linalg.norm(Linv, axis=0)).astype(int) + 1
    if np.prod(2 * nmax + 1) > cap:
        return None
    r = [np.arange(-m, m + 1) for m in nmax]
    g = np.stack(np.meshgrid(*r, indexing='ij'), -1).reshape(-1, 3)
    return g


def unpack(p, N):
    L = np.zeros((3, 3))
    L[0, 0], L[1, 0], L[1, 1], L[2, 0], L[2, 1], L[2, 2] = p[:6]
    s = np.zeros((N, 3)); s[1:] = p[6:].reshape(N - 1, 3)
    return L, s


TRI = [(0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2)]


def energy_grad(p, N, rc, shifted=True):
    L, s = unpack(p, N)
    g = images(L, rc)
    if g is None or abs(np.linalg.det(L)) < 1e-3:
        return 1e6, np.zeros_like(p)
    ds = s[None, :, :] - s[:, None, :]          # (N,N,3) s_j - s_i
    X = ds[:, :, None, :] + g[None, None, :, :]  # (N,N,G,3)
    R = X @ L                                    # cartesian
    r2 = np.einsum('ijgk,ijgk->ijg', R, R)
    mask = (r2 < rc * rc) & (r2 > 1e-12)
    # exclude self image (i==j, n=0) handled by r2>1e-12; overlapping distinct atoms -> huge
    r2m = np.where(mask, r2, 1.0)
    if np.any(mask & (r2 < 0.04)):
        return 1e6, np.zeros_like(p)
    inv6 = r2m ** -3
    v = inv6 * inv6 - 2 * inv6
    dvdr_over_r = (-12 * inv6 * inv6 + 12 * inv6) / r2m  # V'(r)/r
    if shifted:
        rcv = rc
        i6c = rcv ** -6
        vc = i6c * i6c - 2 * i6c
        dvc = (-12 * i6c * i6c + 12 * i6c) / rcv
        r = np.sqrt(r2m)
        v = v - vc - dvc * (r - rcv)
        dvdr_over_r = dvdr_over_r - dvc / r
    v = np.where(mask, v, 0.0)
    dvdr_over_r = np.where(mask, dvdr_over_r, 0.0)
    E = 0.5 * v.sum() / N
    F = 0.5 * dvdr_over_r[..., None] * R / N        # dE/dR for each (i,j,g)
    # dE/dL = sum X^T F
    dL = np.einsum('ijga,ijgb->ab', X, F)
    # dE/ds_j: R depends on s_j - s_i ; d/ds_j = +F L^T, d/ds_i = -F L^T
    Fs = F @ L.T                                    # (N,N,G,3)
    gs_ = Fs.sum(axis=(0, 2)) - Fs.sum(axis=(1, 2))
    grad = np.zeros_like(p)
    for k, (a, b) in enumerate(TRI):
        grad[k] = dL[a, b]
    grad[6:] = gs_[1:].ravel()
    return E, grad


def sums(L, s, rc):
    """Per-atom A12, A6 with direct sum to rc plus continuum tail beyond rc."""
    N = len(s)
    g = images(L, rc, cap=10**7)
    ds = s[None, :, :] - s[:, None, :]
    A6 = A12 = 0.0
    for i in range(N):
        X = ds[i][:, None, :] + g[None, :, :]
        R = X @ L
        r2 = np.einsum('jgk,jgk->jg', R, R)
        m = (r2 < rc * rc) & (r2 > 1e-12)
        r2 = r2[m]
        A6 += (r2 ** -3).sum(); A12 += (r2 ** -6).sum()
    A6 *= 0.5 / N; A12 *= 0.5 / N
    rho = N / abs(np.linalg.det(L))
    A6 += 0.5 * rho * 4 * np.pi * rc ** -3 / 3
    A12 += 0.5 * rho * 4 * np.pi * rc ** -9 / 9
    return A12, A6


def best_scale_energy(L, s, rc=12.0):
    A12, A6 = sums(L, s, rc)
    return -A6 * A6 / A12, (A12 / A6) ** (1 / 6)


def _switch(r, R1, R2):
    """C-infinity switch: 1 for r<=R1, 0 for r>=R2."""
    t = np.clip((r - R1) / (R2 - R1), 0.0, 1.0)
    h = lambda x: np.where(x > 0, np.exp(-1.0 / np.where(x > 0, x, 1.0)), 0.0)
    a, b = h(1 - t), h(t)
    return a / (a + b)


def sums_smooth(L, s, R1=8.0, R2=16.0):
    """A12, A6 per atom: sum of r^-p w(r) over the lattice plus rho/2 * int r^-p (1-w) 4 pi r^2 dr.
    Since (1-w) r^-p is smooth and vanishes near 0, the continuum replacement error is
    superalgebraically small in (R2-R1)."""
    from scipy.integrate import quad
    N = len(s)
    g = images(L, R2, cap=10**7)
    ds = s[None, :, :] - s[:, None, :]
    A6 = A12 = 0.0
    for i in range(N):
        X = ds[i][:, None, :] + g[None, :, :]
        R = X @ L
        r2 = np.einsum('jgk,jgk->jg', R, R)
        m = (r2 < R2 * R2) & (r2 > 1e-12)
        r2 = r2[m]
        w = _switch(np.sqrt(r2), R1, R2)
        A6 += (w * r2 ** -3).sum(); A12 += (w * r2 ** -6).sum()
    A6 *= 0.5 / N; A12 *= 0.5 / N
    rho = N / abs(np.linalg.det(L))
    for p in (6, 12):
        I = quad(lambda r: (1 - _switch(r, R1, R2)) * r ** (2 - p), R1, R2, epsabs=0, epsrel=1e-13, limit=200)[0]
        I += R2 ** (3 - p) / (p - 3)
        if p == 6:
            A6 += 0.5 * rho * 4 * np.pi * I
        else:
            A12 += 0.5 * rho * 4 * np.pi * I
    return A12, A6


def best_scale_energy_smooth(L, s, R1=8.0, R2=16.0):
    A12, A6 = sums_smooth(L, s, R1, R2)
    return -A6 * A6 / A12


def random_start(N, rng):
    while True:
        M = rng.normal(size=(3, 3))
        if abs(np.linalg.det(M)) > 0.2 * np.prod(np.linalg.norm(M, axis=1)):
            break
    M = lll_reduce(M)
    s = rng.random((N, 3)); s[0] = 0
    L = to_lower(M)
    # scale so the minimum distance is ~1.0
    # the minimum distance never exceeds the shortest (reduced) lattice vector
    g = images(L, 1.01 * np.min(np.linalg.norm(L, axis=1)), cap=10**7)
    ds = s[None] - s[:, None]
    X = ds[:, :, None, :] + g[None, None]
    r2 = np.einsum('ijgk,ijgk->ijg', X @ L, X @ L)
    dmin = np.sqrt(r2[r2 > 1e-12].min())
    L = L / dmin * rng.uniform(0.95, 1.1)
    return L, s


def random_start_dense(N, rng):
    """Mode B: random reduced lattice scaled to volume/atom U(0.6, 0.9); atoms placed by
    rejection with minimum image distance >= 0.6."""
    while True:
        while True:
            M = rng.normal(size=(3, 3))
            if abs(np.linalg.det(M)) > 0.2 * np.prod(np.linalg.norm(M, axis=1)):
                break
        L = to_lower(lll_reduce(M))
        L *= (N * rng.uniform(0.6, 0.9) / abs(np.linalg.det(L))) ** (1 / 3)
        if np.min(np.linalg.norm(L, axis=1)) < 0.6:
            continue
        g = images(L, 0.6, cap=10**7)
        s = np.zeros((N, 3))
        ok = True
        for i in range(1, N):
            for _ in range(2000):
                x = rng.random(3)
                X = (x[None, None, :] - s[None, :i, :]) + g[:, None, :]
                if np.sqrt(np.einsum('gjk,gjk->gj', X @ L, X @ L)).min() >= 0.6:
                    break
            else:
                ok = False
                break
            s[i] = x
        if ok:
            return L, s


def pack(L, s):
    return np.concatenate([[L[0, 0], L[1, 0], L[1, 1], L[2, 0], L[2, 1], L[2, 2]], s[1:].ravel()])


def relax(L, s, rc, shifted, rounds=6, maxiter=400):
    N = len(s)
    E = None
    for _ in range(rounds):
        p = pack(L, s)
        res = minimize(energy_grad, p, args=(N, rc, shifted), jac=True, method='L-BFGS-B',
                       options={'maxiter': maxiter, 'gtol': 1e-10, 'ftol': 1e-15})
        L, s = unpack(res.x, N)
        s = s - s[0]
        # lattice reduction + re-express fractional coords
        Lr = lll_reduce(L)
        T = np.rint(Lr @ np.linalg.inv(L))  # Lr = T L
        s = (s @ np.linalg.inv(T)) % 1.0
        s = s - s[0]; s %= 1.0
        L = to_lower(Lr)
        conv = E is not None and abs(res.fun - E) < 1e-12
        E = res.fun
        if conv:
            break
    return L, s, E


MODE = 'A'


def main():
    global MODE
    N, nst, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    if len(sys.argv) > 5:
        MODE = sys.argv[5]
    rng = np.random.default_rng(seed)
    rows = []
    for t in range(nst):
        try:
            L, s = (random_start_dense if MODE == 'B' else random_start)(N, rng)
            L, s, Es = relax(L, s, 3.0, True)
            Ebs = best_scale_energy_smooth(L, s, 4.0, 9.0)
            rows.append((Ebs, Es, L.tolist(), s.tolist()))
        except Exception as e:  # noqa
            rows.append((None, None, None, repr(e)))
    with open(out, 'w') as f:
        json.dump(rows, f)


if __name__ == '__main__':
    main()
