"""Independent float check of the relaxed two-parameter HCP for V(r)=r^-12-2r^-6.

ref    : optimise a (in-plane edge), h (layer spacing), energy per atom e*.
harm   : Bloch-wave ratio Q/G (6x6 generalised eigenproblem), zero class (9x9).
nonlin : adversarial SLSQP search of (E-E0)/G in small supercells, |v|<=|X|/8.

Lattice sums use a smooth split: sum_X f(X) g(|X|) directly, plus the
continuum integral rho*int f (1-g) for the far part, g = erfc((r-R)/w)/2.
Pairs counted once; per-atom normalisation as in lj-hcp-waves.
"""
import sys, json, time
import numpy as np
from scipy.special import erfc, spherical_jn
from scipy.linalg import eigh
from scipy.optimize import minimize

import os
R0, W0 = float(os.environ.get('HCPV_R', 28.0)), float(os.environ.get('HCPV_W', 4.0))
RMAX = R0 + 6 * W0          # g < 1e-17 beyond
RLO = R0 - 6 * W0           # 1-g < 1e-17 below


def V(r):   return r**-12 - 2 * r**-6
def V1(r):  return -12 * r**-13 + 12 * r**-7
def V2(r):  return 156 * r**-14 - 84 * r**-8


def gw(r):  return 0.5 * erfc((r - R0) / W0)


def cell(a, h):
    A = np.array([[a, 0, 0], [a / 2, a * np.sqrt(3) / 2, 0], [0, 0, 2 * h]])
    B = np.array([[0, 0, 0], [a / 2, a / (2 * np.sqrt(3)), h]])
    return A, B


def vectors(a, h, s, t, rmax):
    """All X = L + b_t - b_s with 0<|X|<rmax."""
    A, B = cell(a, h)
    n1 = int(rmax / (a * np.sqrt(3) / 2)) + 2
    n3 = int(rmax / (2 * h)) + 2
    i = np.arange(-n1, n1 + 1); k = np.arange(-n3, n3 + 1)
    I, J, K = np.meshgrid(i, i, k, indexing='ij')
    L = np.stack([I.ravel(), J.ravel(), K.ravel()], 1) @ A + (B[t] - B[s])
    r = np.linalg.norm(L, axis=1)
    m = (r > 1e-9) & (r < rmax)
    return L[m], r[m]


# radial quadrature nodes for the continuum part on [RLO, 700]
def _radial():
    xg, wg = np.polynomial.legendre.leggauss(24)
    edges = np.concatenate([np.arange(RLO, 120, 0.5), np.arange(120, 700.01, 2.0)])
    rr, ww = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        rr.append((hi - lo) / 2 * xg + (hi + lo) / 2); ww.append((hi - lo) / 2 * wg)
    return np.concatenate(rr), np.concatenate(ww)
RQ, WQ = _radial()
RTOP = 700.0
OMG = 1 - gw(RQ)
if os.environ.get('HCPV_SHARP'):              # control: sharp cutoff at R, no tail at all
    gw = lambda r: (r < R0).astype(float)
    OMG = np.zeros_like(RQ)


def energy(a, h):
    rho = 2 / (np.sqrt(3) * a * a * h)       # atoms per volume
    tot = 0.0
    for t in (0, 1):
        X, r = vectors(a, h, 0, t, RMAX)
        tot += np.sum(V(r) * gw(r))
    tail = rho * np.sum(WQ * 4 * np.pi * RQ**2 * V(RQ) * OMG)
    if OMG.any():                             # analytic part beyond the last node (r > RTOP)
        tail += rho * 4 * np.pi * (RTOP**-9 / 9 - 2 * RTOP**-3 / 3)
    return 0.5 * (tot + tail)


def ref():
    from scipy.optimize import minimize as mn
    x = np.array([0.9713, 0.7929])
    f = lambda p: energy(*p)
    for _ in range(6):                        # Newton with finite differences
        d = 2e-5
        g = np.array([(f(x + d * e) - f(x - d * e)) / (2 * d) for e in np.eye(2)])
        H = np.zeros((2, 2))
        for i in range(2):
            for j in range(2):
                ei, ej = d * np.eye(2)[i], d * np.eye(2)[j]
                H[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * d * d)
        x = x - np.linalg.solve(H, g)
    return x, f(x), g


# ---------------------------------------------------------------- harmonic
class Harm:
    def __init__(self, a, h):
        self.a, self.h = a, h
        self.A, self.B = cell(a, h)
        self.Brec = 2 * np.pi * np.linalg.inv(self.A).T
        self.rho_sub = 1 / (np.sqrt(3) * a * a * h)   # one sublattice
        self.X, self.Hc = {}, {}
        for s in (0, 1):
            for t in (0, 1):
                X, r = vectors(a, h, s, t, RMAX)
                n = X / r[:, None]
                c2 = V2(r) * gw(r); c1 = V1(r) / r * gw(r)
                Hm = c2[:, None, None] * n[:, :, None] * n[:, None, :] + \
                    c1[:, None, None] * (np.eye(3)[None] - n[:, :, None] * n[:, None, :])
                self.X[s, t] = X; self.Hc[s, t] = Hm.reshape(-1, 9)
        # nearest neighbours (12 per atom)
        self.NN = {}
        for s in (0, 1):
            for t in (0, 1):
                X, r = vectors(a, h, s, t, 1.2)
                self.NN[s, t] = X
        assert sum(len(self.NN[0, t]) for t in (0, 1)) == 12
        # continuum: constant block  rho_sub int (1-g) H d^3X = c I
        f = V2(RQ) / 3 + 2 * V1(RQ) / (3 * RQ)
        self.Hconst_tail = self.rho_sub * np.sum(WQ * 4 * np.pi * RQ**2 * f * OMG) * np.eye(3)

    def tail_osc(self, p):
        """rho_sub int (1-g) H(X) e^{ip.X} d^3X (real symmetric)."""
        k = np.linalg.norm(p)
        if k < 1e-14:
            return self.Hconst_tail.copy()
        q = k * RQ
        j0, j1, j2 = spherical_jn(0, q), spherical_jn(1, q), spherical_jn(2, q)
        Krr_I = 4 * np.pi * j1 / q; Krr_pp = -4 * np.pi * j2; KI = 4 * np.pi * j0
        base = WQ * RQ**2 * OMG
        cI = np.sum(base * (V2(RQ) * Krr_I + V1(RQ) / RQ * (KI - Krr_I)))
        cP = np.sum(base * (V2(RQ) - V1(RQ) / RQ) * Krr_pp)
        ph = p / k
        return self.rho_sub * (cI * np.eye(3) + cP * np.outer(ph, ph))

    def QG(self, p):
        p = np.asarray(p, float)
        Q = np.zeros((6, 6), complex); G = np.zeros((6, 6), complex)
        # the continuum tail keeps only the zero-frequency Poisson term, valid near the zone
        # centre: evaluate it at p - Gv (fractional coords in [-1/2, 1/2]) with sublattice phases
        Gv = np.round(self.A @ p / (2 * np.pi)) @ self.Brec
        To = self.tail_osc(p - Gv)
        for s in (0, 1):
            for t in (0, 1):
                X = self.X[s, t]; ph = np.exp(1j * X @ p)
                S0 = self.Hc[s, t].sum(0).reshape(3, 3) + self.Hconst_tail
                S1 = (ph @ self.Hc[s, t]).reshape(3, 3) + To * np.exp(1j * Gv @ (self.B[t] - self.B[s]))
                si, ti = slice(3 * s, 3 * s + 3), slice(3 * t, 3 * t + 3)
                # w = U_t e^{ipX} - U_s ;  w^H H w
                Q[si, si] += S0; Q[ti, ti] += S0
                Q[si, ti] += -S1; Q[ti, si] += -S1.conj().T
                Xn = self.NN[s, t]; pn = np.exp(1j * Xn @ p); m = len(Xn)
                G[si, si] += m * np.eye(3); G[ti, ti] += m * np.eye(3)
                G[si, ti] += -pn.sum() * np.eye(3); G[ti, si] += -np.conj(pn.sum()) * np.eye(3)
        Q = (Q + Q.conj().T) / 2 / 8.0          # 1/(4n), n=2
        G = (G + G.conj().T) / 2 / 4.0          # 1/(2n)
        return Q, G

    def ratio(self, p):
        Q, G = self.QG(p)
        w, Z = eigh(Q, G)
        return w[0], Z[:, 0]

    def zero_class(self):
        """9x9: symmetric strain S (6) + relative shift o=u_B-u_A (3)."""
        def Smat(c):
            S = np.zeros((3, 3)); idx = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
            for v, (i, j) in zip(c, idx):
                S[i, j] = S[j, i] = v
            return S
        Ss = [Smat(e) for e in np.eye(6)]
        def wvec(s, t, X, k):   # displacement difference for basis vector k
            if k < 6:
                return X @ Ss[k].T
            o = np.eye(3)[k - 6]
            return np.tile(o * ((t == 1) - (s == 1)), (len(X), 1))
        Q = np.zeros((9, 9)); G = np.zeros((9, 9))
        # continuum tail for strain-strain: rho_sub int (1-g) (SX)^T H (SX), by angular quadrature
        ct, wt = np.polynomial.legendre.leggauss(16); phs = np.linspace(0, 2 * np.pi, 33)[:-1]
        nvec = []; nw = []
        for c, w_ in zip(ct, wt):
            st = np.sqrt(1 - c * c)
            for f in phs:
                nvec.append([st * np.cos(f), st * np.sin(f), c]); nw.append(w_ * 2 * np.pi / 32)
        nvec = np.array(nvec); nw = np.array(nw)
        rad2 = np.sum(WQ * RQ**4 * V2(RQ) * OMG); rad1 = np.sum(WQ * RQ**4 * V1(RQ) / RQ * OMG)
        for s in (0, 1):
            for t in (0, 1):
                X = self.X[s, t]; Hm = self.Hc[s, t].reshape(-1, 3, 3)
                Ws = [wvec(s, t, X, k) for k in range(9)]
                HW = [np.einsum('nij,nj->ni', Hm, Wk) for Wk in Ws]
                for k in range(9):
                    for l in range(9):
                        Q[k, l] += np.sum(Ws[k] * HW[l])
                Xn = self.NN[s, t]
                Wn = [wvec(s, t, Xn, k) for k in range(9)]
                for k in range(9):
                    for l in range(9):
                        G[k, l] += np.sum(Wn[k] * Wn[l])
                # tails (only even parts survive): strain-strain and shift-shift
                for k in range(6):
                    for l in range(6):
                        a_ = nvec @ Ss[k].T; b_ = nvec @ Ss[l].T
                        na = np.sum(nvec * a_, 1); nb = np.sum(nvec * b_, 1)
                        ang2 = np.sum(nw * na * nb); ang1 = np.sum(nw * (np.sum(a_ * b_, 1) - na * nb))
                        Q[k, l] += self.rho_sub * (rad2 * ang2 + rad1 * ang1)
                if s != t:
                    Q[6:, 6:] += self.Hconst_tail
        Q /= 8.0; G /= 4.0
        w, Z = eigh((Q + Q.T) / 2, (G + G.T) / 2)
        return w, Z, Q, G


# ---------------------------------------------------------------- nonlinear
class Super:
    def __init__(self, a, h, n123, rb=10.0):
        A, B = cell(a, h)
        self.L = np.array(n123)[:, None] * A
        pos = []
        for i in range(n123[0]):
            for j in range(n123[1]):
                for k in range(n123[2]):
                    for b in B:
                        pos.append(np.array([i, j, k]) @ A + b)
        self.x = np.array(pos); N = self.N = len(pos)
        Li = np.linalg.inv(self.L)
        I, J, X = [], [], []
        fx = (self.x @ Li) % 1.0
        for i in range(N):
            for t in (0, 1):
                Xv, r = vectors(a, h, i % 2, t, rb)    # bonds from atom i to sublattice t
                f = ((self.x[i] + Xv) @ Li) % 1.0
                df = (f[:, None, :] - fx[None]) % 1.0
                df = np.minimum(df, 1 - df)
                j = np.argmin(np.abs(df).sum(2), 1)
                assert np.all(np.abs(df[np.arange(len(j)), j]).sum(1) < 1e-8)
                I.append(np.full(len(j), i)); J.append(j); X.append(Xv)
        self.I = np.concatenate(I); self.J = np.concatenate(J); self.X = np.concatenate(X)
        self.r0 = np.linalg.norm(self.X, axis=1)
        self.nn = self.r0 < 1.2
        assert self.nn.sum() == 12 * N
        self.E0 = 0.5 * np.sum(V(self.r0)) / N
        # dE/dv per bond at the reference. Site symmetry makes the forces vanish, but the finite
        # bond table at the infinite-lattice a, h leaves a spurious stress; with S free it is
        # subtracted (first-order tail correction), otherwise (E-E0)/G -> -inf as S -> 0.
        self.F0 = (0.5 / N * V1(self.r0) / self.r0)[:, None] * self.X

    def unpack(self, z, withS):
        u = np.zeros((self.N, 3)); u[1:] = z[:3 * (self.N - 1)].reshape(-1, 3)
        S = np.zeros((3, 3))
        if withS:
            c = z[3 * (self.N - 1):]
            S[0, 0], S[1, 1], S[2, 2] = c[:3]; S[0, 1] = S[1, 0] = c[3]
            S[0, 2] = S[2, 0] = c[4]; S[1, 2] = S[2, 1] = c[5]
        return u, S

    def vecs(self, z, withS):
        u, S = self.unpack(z, withS)
        return self.X @ S.T + u[self.J] - u[self.I]          # v for every bond

    def EG(self, z, withS):
        v = self.vecs(z, withS); Y = self.X + v
        r = np.linalg.norm(Y, axis=1)
        E = 0.5 * np.sum(V(r)) / self.N
        G = 0.5 * np.sum(v[self.nn]**2) / self.N
        dE = E - self.E0 - (np.sum(self.F0 * v) if withS else 0.0)
        return dE, G, v, Y, r

    def grad_v(self, gv, withS):
        """chain rule from d/dv(bond) to d/dz."""
        gu = np.zeros((self.N, 3))
        np.add.at(gu, self.J, gv); np.add.at(gu, self.I, -gv)
        out = [gu[1:].ravel()]
        if withS:
            M = gv.T @ self.X                 # dF/dS_ij = sum gv_i X_j
            out.append(np.array([M[0, 0], M[1, 1], M[2, 2], M[0, 1] + M[1, 0],
                                 M[0, 2] + M[2, 0], M[1, 2] + M[2, 1]]))
        return np.concatenate(out)

    def obj(self, z, withS):
        dE, G, v, Y, r = self.EG(z, withS)
        gE = 0.5 / self.N * (V1(r) / r)[:, None] * Y
        if withS: gE = gE - self.F0
        gG = np.zeros_like(v); gG[self.nn] = v[self.nn] / self.N
        gv = gE / G - dE / G**2 * gG
        return dE / G, self.grad_v(gv, withS)

    def cons(self, z, withS):
        v = self.vecs(z, withS)[self.nn]; X = self.X[self.nn]
        return np.sum(X**2, 1) / 64 - np.sum(v**2, 1)

    def cons_jac(self, z, withS):
        v = self.vecs(z, withS)[self.nn]
        I, J, X = self.I[self.nn], self.J[self.nn], self.X[self.nn]
        m = len(v); k = np.arange(m)
        Ju = np.zeros((m, self.N, 3))
        np.add.at(Ju, (k, J), -2 * v); np.add.at(Ju, (k, I), 2 * v)
        out = [Ju[:, 1:, :].reshape(m, -1)]
        if withS:
            M = -2 * v[:, :, None] * X[:, None, :]
            out.append(np.stack([M[:, 0, 0], M[:, 1, 1], M[:, 2, 2], M[:, 0, 1] + M[:, 1, 0],
                                 M[:, 0, 2] + M[:, 2, 0], M[:, 1, 2] + M[:, 2, 1]], 1))
        return np.concatenate(out, 1)

    def maxfrac(self, z, withS):
        v = self.vecs(z, withS)[self.nn]
        return np.max(np.linalg.norm(v, axis=1) / self.r0[self.nn])
