# Full flat class check at an optimum from pd.py: variables = all vertex positions + lattice B
# (physical frame); constraints = face planarity + equal cell volumes.  Reports the first-order
# (KKT) residual and the spectrum of the reduced Hessian of the Lagrangian on the constraint
# tangent space, after removing translation (3), rotation (3) and scaling (1) modes.
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as onp
import autograd.numpy as np
from autograd import grad, jacobian
from scipy.linalg import null_space, lstsq
import pd


def setup(rec):
    s, L, G, w = [onp.array(rec[k]) for k in ('s', 'L', 'G', 'w')]
    vk = pd.combinatorics(s, L, w)
    f = pd.Foam(s, L, w, vk)
    X0 = onp.array(f.vpos(s, L, w)) @ G
    B0 = L @ G
    n = len(s)
    uniq = []
    for fid, (i, j, t) in enumerate(f.fkeys):
        if (i, j, t) < (j, i, tuple(-x for x in t)):
            uniq.append(fid)
    return f, X0, B0, n, uniq


def make_funcs(f, n, uniq, nv):
    polys = f.fpoly
    cells = [[fid for fid, k in enumerate(f.fkeys) if k[0] == i] for i in range(n)]

    def unpack(z):
        X = np.reshape(z[:3 * nv], (nv, 3))
        B = np.reshape(z[3 * nv:], (3, 3))
        return X, B

    def pts(X, B, poly):
        idx = onp.array([v for v, sh in poly])
        sh = onp.array([sh for v, sh in poly], float)
        return X[idx] + np.dot(sh, B)

    def vecarea(P):
        c = np.cross(P[1:-1] - P[0], P[2:] - P[0])
        return 0.5 * np.sum(c, axis=0)

    def S(z):
        X, B = unpack(z)
        A = 0.0
        for fid in uniq:
            va = vecarea(pts(X, B, polys[fid]))
            A = A + np.sqrt(np.sum(va ** 2))
        return (2.0 * A / n) / (pd.det33(B) / n) ** (2.0 / 3.0)

    def vols(X, B):
        out = []
        for i in range(n):
            Ps = [pts(X, B, polys[fid]) for fid in cells[i]]
            c = Ps[0][0]
            v = 0.0
            for P in Ps:
                v = v + np.sum(pd.det3(P[0] - c, P[1:-1] - c, P[2:] - c)) / 6.0
            out.append(v)
        return out

    def cons(z):
        X, B = unpack(z)
        cs = []
        for fid in uniq:
            P = pts(X, B, polys[fid])
            for j in range(3, len(P)):
                cs.append(pd.det3(P[1] - P[0], P[2] - P[0], P[j] - P[0]))
        V = vols(X, B)
        tgt = pd.det33(B) / n
        for i in range(1, n):
            cs.append(V[i] - tgt)
        return np.stack(cs)

    def volsum(z):
        X, B = unpack(z)
        return sum(vols(X, B)) - pd.det33(B)

    return S, cons, volsum


def check(path):
    rec = json.load(open(path))
    f, X0, B0, n, uniq = setup(rec)
    nv = len(X0)
    S, cons, volsum = make_funcs(f, n, uniq, nv)
    z0 = onp.r_[X0.ravel(), B0.ravel()]
    N = len(z0)
    S0 = S(z0)
    c0 = cons(z0)
    gS = grad(S)(z0)
    J = jacobian(cons)(z0)
    lam, *_ = lstsq(J.T, gS)
    res = onp.linalg.norm(gS - J.T @ lam) / onp.linalg.norm(gS)
    sv = onp.linalg.svd(J, compute_uv=False)
    rank = int((sv > sv[0] * 1e-10).sum())
    Z = null_space(J, rcond=1e-10)
    # gauge modes
    gauge = []
    for d in range(3):
        v = onp.zeros((nv + 3, 3)); v[:nv, d] = 1.0
        gauge.append(v.ravel())
    Y = onp.r_[X0, B0]
    for a, b in ((0, 1), (1, 2), (0, 2)):
        v = onp.zeros_like(Y); v[:, a] = -Y[:, b]; v[:, b] = Y[:, a]
        gauge.append(v.ravel())
    gauge.append(Y.ravel())
    Gm = onp.array(gauge).T
    # project gauge into tangent space coordinates and remove
    Cg = Z.T @ Gm
    Qg, _ = onp.linalg.qr(Cg)
    gauge_in_tangent = onp.linalg.norm(Z @ (Z.T @ Gm), axis=0) / onp.linalg.norm(Gm, axis=0)
    P = onp.eye(Z.shape[1]) - Qg @ Qg.T
    W = null_space(Qg.T)
    Zr = Z @ W
    lag = lambda z: S(z) - np.dot(lam, cons(z))
    Hv = jacobian(grad(lag))
    H = Hv(z0)
    Hr = Zr.T @ H @ Zr
    ev = onp.linalg.eigvalsh(0.5 * (Hr + Hr.T))
    out = dict(file=path, n=n, nvert=nv, nvar=N, ncons=len(c0), rank=rank, tangent_dim=Z.shape[1],
               reduced_dim=Zr.shape[1], S=float(S0), S_pd=rec['S'], max_cons=float(onp.abs(c0).max()),
               volsum_err=float(volsum(z0)), grad_norm=float(onp.linalg.norm(gS)),
               kkt_abs_residual=float(onp.linalg.norm(gS - J.T @ lam)), kkt_rel_residual=float(res),
               gauge_in_tangent_min=float(gauge_in_tangent.min()),
               hess_min=float(ev[0]), hess_2nd=float(ev[1]), hess_max=float(ev[-1]),
               n_neg=int((ev < -1e-9).sum()))
    return out


if __name__ == '__main__':
    for p in sys.argv[1:]:
        o = check(p)
        print(json.dumps(o))
        sys.stdout.flush()
