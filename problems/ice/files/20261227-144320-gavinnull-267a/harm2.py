#!/usr/bin/env python3
"""Rigid-molecule harmonic free energy of TIP4P-family water clusters, written independently.

Method: exact (analytic) Hessian of the site-site pair potential in Cartesian site coordinates
(O for Lennard-Jones, H, H, M for charges), contracted onto rigid-body coordinates
(centre-of-mass translation + space-frame rotation vector at theta = 0) with the exact
curvature term sum_a g_a . d2x_a/dtheta_i dtheta_j. Relaxation by Newton steps with this
Hessian (6 smallest |eigenvalues| projected out). No finite differences.
Usage: python harm2.py FILE.xyz ...   (model from the comment 'model=...')
"""
import sys, math
import numpy as np
from scipy.linalg import eigh, expm

OH, ANG, KC = 0.9572, math.radians(104.52), 1389.3526
def from_sigma(q, d, kelvin, sigma):
    e = 4 * kelvin * 0.00831446262
    return q, d, e * sigma ** 12, e * sigma ** 6
MODELS = {"tip4p": (0.52, 0.15, 2510400.0, 2552.24),
          "tip4p-2005": from_sigma(0.5564, 0.1546, 93.2, 3.1589),
          "tip4p-ice": from_sigma(0.5897, 0.1577, 106.1, 3.1668)}
MO, MH, MD = 15.9994, 1.00794, 2.01410
R = 0.00831446262            # kJ/mol/K
CM = 0.01196266              # kJ/mol per cm^-1 (h c N_A)
KB, H, AMU = 1.380649e-23, 6.62607015e-34, 1.66053906660e-27

def read(path):
    L = open(path, encoding="utf-8").read().splitlines()
    n = int(L[0]); com = L[1]
    model = [w[6:] for w in com.split() if w.startswith("model=")]
    xyz = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    return (model[0] if model else "tip4p"), xyz.reshape(-1, 3, 3)

def rigidify(m):
    o = m[:, 0]
    u = m[:, 1] - o; u /= np.linalg.norm(u, axis=1)[:, None]
    v = m[:, 2] - o; v /= np.linalg.norm(v, axis=1)[:, None]
    z = u + v; z /= np.linalg.norm(z, axis=1)[:, None]
    x = u - v; x /= np.linalg.norm(x, axis=1)[:, None]
    c, s = OH * math.cos(ANG / 2), OH * math.sin(ANG / 2)
    return np.stack([o, o + c * z + s * x, o + c * z - s * x], axis=1)

class Cluster:
    def __init__(self, mols, model, mH=MH):
        q, d, self.A, self.C = MODELS[model]
        self.N = len(mols)
        masses = np.array([MO, mH, mH])
        self.m = masses
        com = (mols * masses[None, :, None]).sum(1) / masses.sum()
        # body-frame site offsets (relative to COM) in a reference orientation = current orientation
        o = mols[:, 0]
        z = mols[:, 1] + mols[:, 2] - 2 * o; z /= np.linalg.norm(z, axis=1)[:, None]
        M = o + d * z
        sites = np.stack([mols[:, 0], mols[:, 1], mols[:, 2], M], axis=1)  # N,4,3
        self.ref = sites - com[:, None, :]           # offsets, rotated by R_i
        self.amass = mols - com[:, None, :]          # atom offsets for inertia
        self.com = com
        self.Rm = np.repeat(np.eye(3)[None], self.N, 0)
        self.q = np.array([0.0, q, q, -2 * q])

    def sites(self):
        return self.com[:, None, :] + np.einsum('nij,nsj->nsi', self.Rm, self.ref)

    def evaluate(self, hess=True):
        N = self.N; S = 4 * N
        X = self.sites().reshape(S, 3)
        mol = np.repeat(np.arange(N), 4)
        qs = np.tile(self.q, N)
        isO = np.tile([True, False, False, False], N)
        D = X[:, None, :] - X[None, :, :]
        r2 = (D ** 2).sum(-1)
        other = mol[:, None] != mol[None, :]
        r2 = np.where(other, r2, 1.0)
        r = np.sqrt(r2)
        qq = KC * qs[:, None] * qs[None, :] * other
        phi = qq / r; dphi = -qq / r2; d2 = 2 * qq / (r2 * r)
        oo = isO[:, None] & isO[None, :] & other
        ri6 = np.where(oo, 1 / r2 ** 3, 0.0)
        phi = phi + self.A * ri6 ** 2 - self.C * ri6
        dphi = dphi + (-12 * self.A * ri6 ** 2 + 6 * self.C * ri6) / r
        d2 = d2 + (156 * self.A * ri6 ** 2 - 42 * self.C * ri6) / r2
        E = 0.5 * phi.sum()
        U = D / r[..., None]
        g = (dphi[..., None] * U).sum(1)                   # dE/dx_a, S,3
        off = (X - np.repeat(self.com, 4, 0))              # site offset from COM, S,3
        gm = g.reshape(N, 4, 3)
        gc = gm.sum(1)
        gt = np.cross(off.reshape(N, 4, 3), gm).sum(1)     # dE/dtheta = sum r x g
        grad = np.concatenate([gc, gt], 1)                  # N,6
        if not hess:
            return E, grad
        B = d2[..., None, None] * U[..., :, None] * U[..., None, :] + \
            (dphi / r)[..., None, None] * (np.eye(3) - U[..., :, None] * U[..., None, :])
        B[~other] = 0.0
        K = -B
        idx = np.arange(S)
        K[idx, idx] = B.sum(1)
        K = K.transpose(0, 2, 1, 3).reshape(3 * S, 3 * S)
        J = np.zeros((3 * S, 6 * N))
        for a in range(S):
            i = mol[a]; rx, ry, rz = off[a]
            J[3 * a:3 * a + 3, 6 * i:6 * i + 3] = np.eye(3)
            # dx = dtheta x r = -[r]x dtheta
            J[3 * a:3 * a + 3, 6 * i + 3:6 * i + 6] = -np.array([[0, -rz, ry], [rz, 0, -rx], [-ry, rx, 0]])
        Hs = J.T @ (K @ J)
        for i in range(N):
            G = np.zeros((3, 3))
            for s in range(4):
                gg, rr = gm[i, s], off.reshape(N, 4, 3)[i, s]
                G += 0.5 * (np.outer(rr, gg) + np.outer(gg, rr)) - np.dot(gg, rr) * np.eye(3)
            Hs[6 * i + 3:6 * i + 6, 6 * i + 3:6 * i + 6] += G
        Hs = 0.5 * (Hs + Hs.T)
        return E, grad, Hs

    def move(self, step):
        st = step.reshape(self.N, 6)
        self.com = self.com + st[:, :3]
        for i in range(self.N):
            t = st[i, 3:]
            Kx = np.array([[0, -t[2], t[1]], [t[2], 0, -t[0]], [-t[1], t[0], 0]])
            self.Rm[i] = expm(Kx) @ self.Rm[i]

    def massmatrix(self):
        Mm = np.zeros((6 * self.N, 6 * self.N))
        A = np.einsum('nij,naj->nai', self.Rm, self.amass)
        for i in range(self.N):
            Mm[6 * i:6 * i + 3, 6 * i:6 * i + 3] = np.eye(3) * self.m.sum()
            I = np.zeros((3, 3))
            for a in range(3):
                rr = A[i, a]
                I += self.m[a] * (np.dot(rr, rr) * np.eye(3) - np.outer(rr, rr))
            Mm[6 * i + 3:, 6 * i + 3:][:3, :3] = I
        return Mm

    def atoms(self):
        A = np.einsum('nij,naj->nai', self.Rm, self.amass)
        return self.com[:, None, :] + A

def newton(cl, tol=1e-9, maxit=40):
    E, g, Hs = cl.evaluate()
    hist = [E]
    for it in range(maxit):
        if np.abs(g).max() < tol:
            break
        w, V = np.linalg.eigh(Hs)
        order = np.argsort(np.abs(w))
        keep = order[6:]
        gv = V[:, keep].T @ g.ravel()
        step = -V[:, keep] @ (gv / np.abs(w[keep]))
        mx = np.abs(step).max()
        if mx > 0.05:
            step *= 0.05 / mx
        cl.move(step)
        E, g, Hs = cl.evaluate()
        hist.append(E)
    return E, g, Hs, hist

def thermo(freqs_cm, Icl, T):
    eps = freqs_cm * CM
    zpe = 0.5 * eps.sum()
    if T == 0:
        return zpe
    RT = R * T
    fv = zpe + RT * np.log1p(-np.exp(-eps / RT)).sum()
    Ikg = Icl * AMU * 1e-20
    qrot = math.sqrt(math.pi) * np.prod(np.sqrt(8 * math.pi ** 2 * Ikg * KB * T / H ** 2))
    return fv - RT * math.log(qrot)

def analyse(cl, Hs):
    Mm = cl.massmatrix()
    lam = eigh(Hs, Mm, eigvals_only=True)
    order = np.argsort(np.abs(lam))
    removed = lam[order[:6]]; lamk = np.sort(lam[order[6:]])
    nu = np.sign(lamk) * np.sqrt(np.abs(lamk) * 1e26) / (2 * math.pi * 2.99792458e10)
    nrem = np.sqrt(np.abs(removed) * 1e26) / (2 * math.pi * 2.99792458e10)
    at = cl.atoms().reshape(-1, 3)
    mw = np.tile(cl.m, cl.N)
    c = (at * mw[:, None]).sum(0) / mw.sum()
    rr = at - c
    Itot = (mw[:, None, None] * ((rr ** 2).sum(1)[:, None, None] * np.eye(3) - rr[:, :, None] * rr[:, None, :])).sum(0)
    Icl = np.linalg.eigvalsh(Itot)
    return nu, nrem, Icl

def main(paths):
    print("file model n E_rigidified E_relaxed max|grad| newton_steps n_imag nu_min nu_max removed_max "
          "zpe F50 F100 F150 zpe_D FD150")
    for p in paths:
        model, mols = read(p)
        mols = rigidify(mols)
        cl = Cluster(mols, model)
        E0, _ = cl.evaluate(hess=False)
        E, g, Hs, hist = newton(cl)
        nu, nrem, Icl = analyse(cl, Hs)
        nimag = int((nu < 0).sum())
        vals = [thermo(nu, Icl, T) for T in (0, 50, 100, 150)]
        # D2O: same relaxed atom positions, new masses / COM
        clD = Cluster(cl.atoms(), model, mH=MD)
        ED, gD, HD = clD.evaluate()
        nuD, _, IclD = analyse(clD, HD)
        vD = [thermo(nuD, IclD, T) for T in (0, 150)]
        name = p.replace("\\", "/").split("/")[-1]
        print(f"{name} {model} {cl.N} {E0:.4f} {E:.4f} {np.abs(g).max():.1e} {len(hist)-1} {nimag} "
              f"{nu.min():.2f} {nu.max():.1f} {nrem.max():.3f} " + " ".join(f"{v:.3f}" for v in vals + vD), flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "--monomer":
        model, mols = read(sys.argv[2]); cl = Cluster(rigidify(mols)[:1], model)
        Mm = cl.massmatrix(); I = np.linalg.eigvalsh(Mm[3:, 3:])
        print("monomer rotational constants cm^-1:", H / (8 * math.pi ** 2 * 2.99792458e10 * I * AMU * 1e-20))
    elif sys.argv[1] == "--fdcheck":
        # control: compare analytic rigid-body Hessian with central differences of the analytic gradient
        model, mols = read(sys.argv[2]); cl = Cluster(rigidify(mols), model)
        E, g, Hs, hist = newton(cl)
        rng = np.random.default_rng(1)
        import copy
        for k in range(3):
            v = rng.standard_normal(6 * cl.N); v /= np.linalg.norm(v)
            h = 1e-4
            a = copy.deepcopy(cl); a.move(h * v); Ea, _ = a.evaluate(hess=False)
            b = copy.deepcopy(cl); b.move(-h * v); Eb, _ = b.evaluate(hess=False)
            print("vHv analytic %.6f  energy 2nd diff %.6f" % (v @ Hs @ v, (Ea + Eb - 2 * E) / h ** 2))
    else:
        main(sys.argv[1:])
