"""Multi-start global search over periodic arrangements with 3 atoms per cell
(numerical only).  V(r) = r^-12 - 2 r^-6, every pair once, energy per atom.

Variables: the three lattice rows (9 numbers, rotations are left free) and the
fractional coordinates of atoms 2 and 3 (atom 1 at the origin).  Energy is a direct
lattice sum of the shifted-force potential phi(s) = V(s) - V(sc) - (s-sc) V'(sc),
s = r^2 < sc = rc^2, with an analytic gradient, minimised by L-BFGS-B.  After every
chunk of iterations the basis is LLL-reduced and the atoms wrapped into the cell
(changes the description, not the arrangement).

Stage 1: rc = RC1 from random starts.  Stage 2: re-relax the stage-1 minima with
rc = RC2.  The final energy of the best candidates is evaluated separately with the
topic's Ewald tool (crystal.py energy FILE, best scale).

Stage-2 candidates: up to 3 per distinct stage-1 energy (rounded to 1e-6) within
WIN of the lowest stage-1 energy, at most 400.

usage: python search3g.py NSTART SEED NPROC OUT.json [RC1 WIN]
"""
import sys, json, time, math
import numpy as np
from scipy.optimize import minimize

NAT = 3
RC1 = float(sys.argv[5]) if len(sys.argv) > 5 else 3.0
WIN = float(sys.argv[6]) if len(sys.argv) > 6 else 0.05
RC2 = 10.0


def lll(B, delta=0.75):
    B = B.copy(); n = 3
    def gs(B):
        Q = np.zeros_like(B); mu = np.zeros((n, n))
        for i in range(n):
            Q[i] = B[i]
            for j in range(i):
                mu[i, j] = B[i] @ Q[j] / (Q[j] @ Q[j]); Q[i] -= mu[i, j] * Q[j]
        return Q, mu
    k = 1; it = 0
    while k < n and it < 1000:
        it += 1
        Q, mu = gs(B)
        for j in range(k - 1, -1, -1):
            q = round(mu[k, j])
            if q:
                B[k] -= q * B[j]; Q, mu = gs(B)
        if Q[k] @ Q[k] >= (delta - mu[k, k - 1] ** 2) * (Q[k - 1] @ Q[k - 1]):
            k += 1
        else:
            B[[k, k - 1]] = B[[k - 1, k]]; k = max(k - 1, 1)
    return B


def reduce_cell(L, F):
    Lr = lll(L)
    U = np.rint(Lr @ np.linalg.inv(L))            # Lr = U L, U unimodular
    Fr = F @ np.linalg.inv(U)                    # r = f L = f U^-1 Lr
    Fr = Fr - np.floor(Fr)
    Fr = Fr - Fr[0]
    return Lr, Fr


def make_energy(rc):
    sc = rc * rc
    Vs_c = -6 * sc ** -7 + 6 * sc ** -4           # dV/ds at sc
    V_c = sc ** -6 - 2 * sc ** -3

    def energy(x, want_grad=True):
        L = x[:9].reshape(3, 3)
        F = np.vstack([np.zeros(3), x[9:].reshape(NAT - 1, 3)])
        det = abs(np.linalg.det(L))
        if det < 0.3 * NAT:                       # density far above any sensible value
            return 1e6, np.zeros_like(x)
        Binv = np.linalg.inv(L)                  # columns = reciprocal vectors
        R = np.ceil(rc * np.linalg.norm(Binv, axis=0)).astype(int) + 1
        dF = F[None, :, :] - F[:, None, :]       # (i,j) -> f_j - f_i
        sh = np.ceil(np.abs(dF).max(axis=(0, 1))).astype(int)
        R = R + sh
        if np.prod(2 * R + 1) > 400000:
            return 1e6, np.zeros_like(x)
        rngs = [np.arange(-r, r + 1) for r in R]
        n = np.stack(np.meshgrid(*rngs, indexing='ij'), -1).reshape(-1, 3)
        E = 0.0; gL = np.zeros((3, 3)); gF = np.zeros((NAT, 3))
        for i in range(NAT):
            for j in range(NAT):
                g = dF[i, j] + n
                d = g @ L
                s = np.einsum('ij,ij->i', d, d)
                m = s < sc
                if i == j:
                    m &= s > 1e-12
                g = g[m]; d = d[m]; s = s[m]
                if s.size and s.min() < 0.05:
                    return 1e6, np.zeros_like(x)
                E += np.sum(s ** -6 - 2 * s ** -3 - V_c - (s - sc) * Vs_c)
                if want_grad:
                    wgt = 2 * (-6 * s ** -7 + 6 * s ** -4 - Vs_c)      # d phi/ds * 2
                    wd = wgt[:, None] * d
                    gL += g.T @ wd
                    gj = wd.sum(0) @ L.T
                    gF[j] += gj; gF[i] -= gj
        c = 1.0 / (2 * NAT)
        return E * c, np.concatenate([(gL * c).ravel(), (gF[1:] * c).ravel()])
    return energy


def relax(L, F, rc, chunks=30, it=300, gtol=1e-10):
    en = make_energy(rc)
    best = None
    for _ in range(chunks):
        L, F = reduce_cell(L, F)
        x0 = np.concatenate([L.ravel(), F[1:].ravel()])
        r = minimize(en, x0, jac=True, method='L-BFGS-B',
                     options=dict(maxiter=it, gtol=gtol, ftol=1e-15, maxcor=30))
        L = r.x[:9].reshape(3, 3); F = np.vstack([np.zeros(3), r.x[9:].reshape(NAT - 1, 3)])
        if r.nit < it:
            break
    L, F = reduce_cell(L, F)
    e, g = en(np.concatenate([L.ravel(), F[1:].ravel()]))
    return L, F, e, float(np.abs(g).max())


def nn_fingerprint(L, F, k=24):
    """sorted distances from each atom to its k nearest neighbours, scaled by the first"""
    n = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 3, indexing='ij'), -1).reshape(-1, 3)
    out = []
    for i in range(NAT):
        ds = []
        for j in range(NAT):
            d = (F[j] - F[i] + n) @ L
            r = np.sqrt(np.einsum('ij,ij->i', d, d)); ds.append(r[r > 1e-8])
        ds = np.sort(np.concatenate(ds))[:k]
        out.append(ds)
    out = np.sort(np.array(out), axis=0)
    return (out / out[0, 0]).round(4).tolist()


def random_start(rng):
    kind = rng.integers(0, 3)
    rho = rng.uniform(1.15, 1.7)
    for _ in range(1000):
        if kind == 0:                            # generic Gaussian cell
            L = rng.normal(size=(3, 3))
            if abs(np.linalg.det(L)) < 0.05:
                continue
            L, _ = reduce_cell(L, np.zeros((NAT, 3)))
            L *= (NAT / rho / abs(np.linalg.det(L))) ** (1 / 3)
            F = np.vstack([np.zeros(3), rng.uniform(0, 1, (NAT - 1, 3))])
        elif kind == 1:                          # three-layer stacking of a random planar lattice
            a = rng.uniform(0.8, 1.6); b = rng.uniform(a, 2.2) if rng.random() < 0.3 else rng.uniform(a, 1.4 * a)
            ang = rng.uniform(math.pi / 3, math.pi / 2)
            u = np.array([math.sqrt(a), 0, 0]); v = math.sqrt(b) * np.array([math.cos(ang), math.sin(ang), 0])
            h = rng.uniform(0.4, 1.4, 3)
            p = rng.uniform(0, 1, (3, 2))
            sh = p.sum(0)
            w = sh[0] * u + sh[1] * v + np.array([0, 0, h.sum()])
            L = np.array([u, v, w])
            pos = [np.zeros(3), p[0, 0] * u + p[0, 1] * v + [0, 0, h[0]],
                   (p[0, 0] + p[1, 0]) * u + (p[0, 1] + p[1, 1]) * v + [0, 0, h[0] + h[1]]]
            F = np.array(pos) @ np.linalg.inv(L)
            L, F = reduce_cell(L, F)
            L *= (NAT / rho / abs(np.linalg.det(L))) ** (1 / 3)
        else:                                    # strongly anisotropic cell
            d = np.exp(rng.uniform(-1.2, 1.2, 3))
            L = np.diag(d) @ (np.eye(3) + 0.3 * rng.normal(size=(3, 3)))
            L, _ = reduce_cell(L, np.zeros((NAT, 3)))
            L *= (NAT / rho / abs(np.linalg.det(L))) ** (1 / 3)
            F = np.vstack([np.zeros(3), rng.uniform(0, 1, (NAT - 1, 3))])
        # reject starts with a pair closer than 0.75
        n = np.stack(np.meshgrid(*[np.arange(-2, 3)] * 3, indexing='ij'), -1).reshape(-1, 3)
        dmin = 9.0
        for i in range(NAT):
            for j in range(NAT):
                dd = (F[j] - F[i] + n) @ L
                r = np.sqrt(np.einsum('ij,ij->i', dd, dd)); r = r[r > 1e-9]
                dmin = min(dmin, r.min())
        if dmin > 0.75:
            return int(kind), L, F
    return int(kind), L, F


def one(args):
    k, seed = args
    rng = np.random.default_rng([seed, k])
    t0 = time.time()
    kind, L, F = random_start(rng)
    try:
        L1, F1, e1, g1 = relax(L, F, RC1)
    except Exception as ex:                       # report, do not hide
        return dict(k=k, kind=kind, err=repr(ex))
    return dict(k=k, kind=kind, e1=e1, g1=g1, L=L1.tolist(), F=F1.tolist(), t=time.time() - t0)


def stage2(rec):
    L, F = np.array(rec['L']), np.array(rec['F'])
    L2, F2, e2, g2 = relax(L, F, RC2, chunks=20, it=400, gtol=1e-11)
    rec = dict(rec); rec.update(e2=e2, g2=g2, L2=L2.tolist(), F2=F2.tolist(), fp=nn_fingerprint(L2, F2, 12))
    return rec


if __name__ == '__main__':
    from multiprocessing import Pool
    NS, SEED, NP, OUT = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    t0 = time.time()
    with Pool(NP) as pool:
        res = pool.map(one, [(k, SEED) for k in range(NS)], chunksize=4)
    ok = [r for r in res if 'e1' in r]
    print('stage 1: %d starts, %d errors, %.0f s' % (NS, NS - len(ok), time.time() - t0), flush=True)
    ok.sort(key=lambda r: r['e1'])
    # distinct stage-1 minima (energy rounded to 1e-6)
    seen = {}; reps = []
    for r in ok:
        key = round(r['e1'], 6)
        seen[key] = seen.get(key, 0) + 1
        if seen[key] <= 3:
            reps.append(r)
    emin = ok[0]['e1']
    cand = [r for r in reps if r['e1'] < emin + WIN][:400]
    with Pool(NP) as pool:
        res2 = pool.map(stage2, cand, chunksize=1)
    res2.sort(key=lambda r: r['e2'])
    print('stage 2: %d candidates, %.0f s total' % (len(cand), time.time() - t0), flush=True)
    hist = {}
    for r in ok:
        key = round(r['e1'], 5); hist[key] = hist.get(key, 0) + 1
    json.dump(dict(nstart=NS, seed=SEED, rc1=RC1, rc2=RC2, win=WIN, n_ok=len(ok),
                   errors=[r for r in res if 'err' in r][:20],
                   stage1_hist=sorted(hist.items())[:60],
                   kinds=[sum(1 for r in ok if r['kind'] == q) for q in range(3)],
                   stage2=res2[:60]), open(OUT, 'w'))
    for r in res2[:15]:
        print('e2=%.9f g=%.1e e1=%.7f kind=%d fp=%s' % (r['e2'], r['g2'], r['e1'], r['kind'], r['fp'][0][:8]))
