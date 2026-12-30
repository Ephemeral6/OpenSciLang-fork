"""Numerical test of the pair-decoupled bound for 3-atom cells.
-2E = S(L) + (2/3)[X(t1) + X(t2) + X(t2 - t1)],  X(t) = sum_{lam in L} w(|t+lam|^2), S = sum' w(|lam|^2).
D(L) = S(L) + 2 max_t X(t)  >= -2E for every 3-atom crystal with lattice L.
Lattice in Bai params: u=(sqrt a,0,0), v=(m/sqrt a, sqrt(b-m^2/a),0), w=(s1*u+s2*v, H).
"""
import numpy as np, sys
from scipy.optimize import minimize

D0 = 0.971230848
RC = 7.0


def basis(a, b, m, s1, s2, H):
    ux = np.sqrt(a); vx = m / ux; vy = np.sqrt(b - m * m / a)
    u = np.array([ux, 0, 0]); v = np.array([vx, vy, 0])
    w = np.array([s1 * ux + s2 * vx, s2 * vy, H])
    return np.array([u, v, w]).T  # columns


class Lat:
    def __init__(self, B, rc=RC):
        self.B = B
        self.vol = abs(np.linalg.det(B))
        G = np.linalg.inv(B)
        # n range: |n_k| <= rc*|row k of B^-1| + 2
        N = [int(rc * np.linalg.norm(G[k]) + 4) for k in range(3)]
        g = np.meshgrid(*[np.arange(-n, n + 1) for n in N], indexing='ij')
        n = np.stack([x.ravel() for x in g], 1)
        P = n @ B.T
        q = (P * P).sum(1)
        keep = q < (rc + 6) ** 2
        self.P = P[keep]
        self.rc = rc

    def X(self, t):
        t = np.atleast_2d(t)
        if len(t) > 256:
            return np.concatenate([self.X(t[i:i + 256]) for i in range(0, len(t), 256)])
        # reduce t to the cell
        f = t @ np.linalg.inv(self.B).T
        f = f - np.floor(f)
        t = f @ self.B.T
        best = np.full(len(t), -np.inf)
        # sum around nearest images: shift by -1..0 in each coordinate to centre
        tot = np.zeros(len(t))
        d = t[:, None, :] + self.P[None]
        q = (d * d).sum(-1)
        m = q < self.rc ** 2
        s3 = np.where(m, q, 1.0) ** -3
        val = np.where(m, 2 * s3 - s3 * s3, 0).sum(1)
        cnt = m.sum(1)
        R2 = (cnt * self.vol / (4 / 3 * np.pi)) ** (2 / 3)
        val += 2 * 4 * np.pi / (3 * R2 ** 1.5 * self.vol)
        return val

    def S(self):
        q = (self.P ** 2).sum(1)
        m = (q < self.rc ** 2) & (q > 1e-12)
        s3 = q[m] ** -3
        R2 = ((m.sum() + 1) * self.vol / (4 / 3 * np.pi)) ** (2 / 3)
        return (2 * s3 - s3 * s3).sum() + 2 * 4 * np.pi / (3 * R2 ** 1.5 * self.vol)


def maxX(L, nstart=400, seed=0):
    rng = np.random.default_rng(seed)
    F = rng.random((nstart, 3))
    T = F @ L.B.T
    v = L.X(T)
    idx = np.argsort(-v)[:12]
    best = (-np.inf, None)
    for i in idx:
        r = minimize(lambda x: -L.X(x)[0], T[i], method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-12, 'maxiter': 4000})
        if -r.fun > best[0]:
            best = (-r.fun, r.x)
    return best


def fcc_params(d=D0):
    return (d * d, 2 * d * d, 0.0, 0.5, 0.5, 1.5 * d)


if __name__ == '__main__':
    p = fcc_params()
    L = Lat(basis(*p))
    g = np.array([D0 / 2, D0 / np.sqrt(2), D0 / 2])
    S = L.S(); Xg = L.X(g)[0]; X2g = L.X(2 * g)[0]
    print('FCC110: S=%.6f X(g)=%.6f X(2g)=%.6f -2E=%.6f' % (S, Xg, X2g, S + (2 / 3) * (2 * Xg + X2g)))
    xm, tm = maxX(L)
    print('max X = %.6f at t=%s (frac %s); D = %.6f' % (xm, tm, np.round(np.linalg.solve(L.B, tm) % 1, 5), S + 2 * xm))
