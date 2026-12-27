# Does the stretched power-diagram family span the tangent space of the full flat class at an
# optimum from pd.py?  D = dz/dtheta (z = vertex positions + lattice, equal-volume weights solved
# implicitly); reports rank of D modulo the 7 gauge modes, rank of [D | gauge], the tangency of D
# (central differences of the fullflat constraints), and the final equal-volume residual.
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as onp
import autograd.numpy as np
from autograd import jacobian
import pd, fullflat


def check(path):
    rec = json.load(open(path))
    s, L, G, w = [onp.array(rec[k]) for k in ('s', 'L', 'G', 'w')]
    n = len(s)
    pr = pd.Problem(s, L, True)
    th = onp.r_[s[1:].ravel(), L[1, 0], L[1, 1], L[2, 0], L[2, 1], L[2, 2],
                G[1, 0], G[1, 1], G[2, 0], G[2, 1], G[2, 2]]
    f = pr.build(th, w)
    wr = w[1:]

    def zfun(th_, wr_):
        s_, L_, G_ = pr.unpack(th_)
        wf = np.concatenate([np.zeros(1), wr_])
        X = np.dot(f.vpos(s_, L_, wf), G_)
        return np.concatenate([np.reshape(X, (-1,)), np.reshape(np.dot(L_, G_), (-1,))])

    def Vfun(th_, wr_):
        s_, L_, G_ = pr.unpack(th_)
        vols = f.evaluate(s_, L_, np.concatenate([np.zeros(1), wr_]), G_)[1]
        return vols[1:] - pd.det33(L_) / n

    tgt = pd.det33(L) / n
    vres = float(onp.abs(Vfun(th, wr)).max())
    Dth = jacobian(zfun, 0)(th, wr)
    Dw = jacobian(zfun, 1)(th, wr)
    Vth = jacobian(Vfun, 0)(th, wr)
    Vw = jacobian(Vfun, 1)(th, wr)
    D = Dth - Dw @ onp.linalg.solve(Vw, Vth)

    # same vertex ordering / faces as fullflat.check
    f2, X0, B0, n2, uniq = fullflat.setup(rec)
    z0 = onp.r_[X0.ravel(), B0.ravel()]
    assert onp.abs(zfun(th, wr) - z0).max() < 1e-12
    nv = len(X0)
    S, cons, volsum = fullflat.make_funcs(f2, n, uniq, nv)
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
    Qg, _ = onp.linalg.qr(Gm)
    Dn = D / onp.linalg.norm(D, axis=0)
    Dp = Dn - Qg @ (Qg.T @ Dn)
    sv = onp.linalg.svd(Dp, compute_uv=False)
    rank_mod_gauge = int((sv > sv[0] * 1e-8).sum())
    M = onp.c_[Dn, Gm / onp.linalg.norm(Gm, axis=0)]
    svm = onp.linalg.svd(M, compute_uv=False)
    rank_with_gauge = int((svm > svm[0] * 1e-8).sum())
    # tangency: directional derivative of the constraints along each column of D
    h = 1e-6
    c0 = onp.array(cons(z0))
    tan = 0.0
    for k in range(Dn.shape[1]):
        dc = (onp.array(cons(z0 + h * Dn[:, k])) - onp.array(cons(z0 - h * Dn[:, k]))) / (2 * h)
        tan = max(tan, float(onp.linalg.norm(dc)))
    rng = onp.random.default_rng(0)
    rnd = []
    for _ in range(5):
        u = rng.normal(size=len(z0)); u /= onp.linalg.norm(u)
        rnd.append(float(onp.linalg.norm((onp.array(cons(z0 + h * u)) - onp.array(cons(z0 - h * u))) / (2 * h))))
    return dict(file=path, n=n, nparam=len(th), tgt=float(tgt), vol_abs_res=vres, vol_rel_res=vres / float(tgt),
                rank_mod_gauge=rank_mod_gauge, sv_min_rel=float(sv[-1] / sv[0]),
                rank_with_gauge=rank_with_gauge, max_cons=float(onp.abs(c0).max()),
                tangency_max=tan, random_dir_min=min(rnd))


if __name__ == '__main__':
    for p in sys.argv[1:]:
        print(json.dumps(check(p)))
        sys.stdout.flush()
