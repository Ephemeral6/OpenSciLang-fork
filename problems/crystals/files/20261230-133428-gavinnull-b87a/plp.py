"""Numerics: LP-optimised Z3 penalty for the pair-decoupled bound, via plib.so.
usage: python plp.py K a b m s1 s2 H"""
import ctypes as C, numpy as np, sys, itertools, os
from scipy.optimize import linprog

lib = C.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plib.so'))
dp = C.POINTER(C.c_double)
lib.xval.restype = C.c_double; lib.sval.restype = C.c_double; lib.fval.restype = C.c_double
lib.refine.restype = C.c_double; lib.set_lat.restype = C.c_int; lib.set_excl.argtypes = [C.c_double]
lib.set_rc.argtypes = [C.c_double]
if os.environ.get('PRC'):  # direct-space cutoff (default 7; continuum tail beyond it)
    lib.set_rc(float(os.environ['PRC']))
HMAX, HSG, SEP = 1.35, 0.54, 0.735


def ptr(a):
    return a.ctypes.data_as(dp)


def nlist(K):
    out = []
    for n in itertools.product(range(-K, K + 1), repeat=3):
        if sum(n) % 3 == 0 or n < tuple(-x for x in n):
            continue
        out.append(n)
    return np.array(out, float)


def indom(F, H, hm):
    z = F[:, 2] % 1.0
    r = hm / H
    return np.ones(len(F), bool) if r >= 0.5 else (z <= r) | (z >= 1 - r)


def exclmask(F, B, r):
    m = np.zeros(len(F), bool)
    for c in (1 / 3, 2 / 3):
        d = F - c; d = d - np.floor(d + 0.5)
        for sh in itertools.product((-1, 0, 1), repeat=3):
            x = (d + np.array(sh)) @ B.T
            m |= (x * x).sum(1) < r * r
    return m


def bound(L, K=1, G=24, iters=40, verbose=False, Ns=None, excl=0.0):
    L = np.array(L, float)
    if lib.set_lat(ptr(L)) != 1:
        return None
    S = lib.sval()
    gx = np.zeros(G ** 3); gq = np.zeros(G ** 3)
    lib.grid(G, ptr(gx), ptr(gq))
    g = (np.arange(G) + 0.5) / G
    F = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
    H = L[5]
    ok = gq >= SEP
    dall = ok & indom(F, H, HMAX); dsg = ok & indom(F, H, HSG)
    if excl > 0:
        a_, b_, m_, s1_, s2_, H_ = L; ux = a_ ** .5; vx = m_ / ux; vy = (b_ - m_ * m_ / a_) ** .5
        Bm = np.array([[ux, vx, s1_ * ux + s2_ * vx], [0, vy, s2_ * vy], [0, 0, H_]])
        dsg = dsg & ~exclmask(F, Bm, excl)
    if not dsg.any():
        return None
    Ns = nlist(K) if Ns is None else Ns
    nN = len(Ns)
    selA = dall & (gx > gx[dall].max() - 2.5); selS = dsg & (gx > gx[dsg].max() - 2.5)
    PA, XA = F[selA], gx[selA]; PS, XS = F[selS], gx[selS]
    c = np.zeros(nN)
    rng = np.random.default_rng(0)
    for it in range(iters):
        AA = np.cos(2 * np.pi * PA @ Ns.T) + 0.5; AS = np.cos(2 * np.pi * PS @ Ns.T) + 0.5
        obj = np.concatenate([np.zeros(nN), [4 / 3, 2 / 3]])
        Aub = np.vstack([np.hstack([AA, -np.ones((len(PA), 1)), np.zeros((len(PA), 1))]),
                         np.hstack([AS, np.zeros((len(PS), 1)), -np.ones((len(PS), 1))])])
        bub = -np.concatenate([XA, XS])
        res = linprog(obj, A_ub=Aub, b_ub=bub, bounds=[(0, 20)] * nN + [(None, None)] * 2, method='highs')
        c = res.x[:nN]; zA, zS = res.x[nN], res.x[nN + 1]
        lib.set_pen(nN, ptr(np.ascontiguousarray(Ns.ravel())), ptr(c))
        new = []
        bestA = bestS = -np.inf
        for (dom, hm, PX, z, tag) in ((dall, HMAX, None, zA, 'A'), (dsg, HSG, None, zS, 'S')):
            pv = np.where(dom, gx + (np.cos(2 * np.pi * F @ Ns.T) + 0.5) @ c, -np.inf)
            idx = np.argsort(-pv)[:10]
            st = np.ascontiguousarray(np.vstack([F[idx], rng.random((6, 3))]))
            vals = np.zeros(len(st))
            lib.set_excl(C.c_double(excl if tag == 'S' else 0.0))
            b = lib.refine(len(st), ptr(st), C.c_double(hm), C.c_double(0.5 / G), ptr(vals))
            lib.set_excl(C.c_double(0.0))
            if tag == 'A': bestA = b
            else: bestS = b
            for p, v in zip(st, vals):
                if v > z + 1e-8:
                    new.append((tag, p % 1.0))
        if verbose:
            print('it %d LP %.7f true %.7f  c=%s' % (it, S + (2 / 3) * (zS + 2 * zA), S + (2 / 3) * (bestS + 2 * bestA),
                                                     {tuple(int(x) for x in n): round(v, 4) for n, v in zip(Ns, c) if v > 1e-5}))
        bound.info = (it + 1, not new)  # (cutting-plane rounds used, converged: no violated cut left)
        if not new:
            break
        for tag, p in new:
            mq = C.c_double(); x = lib.xval(ptr(np.ascontiguousarray(p)), C.byref(mq))
            if tag == 'A' or True:
                if indom(p[None], H, HMAX)[0]:
                    PA = np.vstack([PA, p]); XA = np.append(XA, x)
                if indom(p[None], H, HSG)[0] and (excl <= 0 or not exclmask(p[None], Bm, excl)[0]):
                    PS = np.vstack([PS, p]); XS = np.append(XS, x)
    return S + (2 / 3) * (bestS + 2 * bestA), S, bestA, bestS, c, Ns


if __name__ == '__main__':
    K = int(sys.argv[1]); L = [float(x) for x in sys.argv[2:8]]
    r = bound(L, K, verbose=True)
    print('B = %.7f  S=%.6f Fmax=%.6f Fsg=%.6f' % r[:4])
