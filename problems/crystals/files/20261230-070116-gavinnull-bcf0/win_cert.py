#!/usr/bin/env python3
"""Window-complement certificate for the 3-layer stacking family T of record 587b
(self-written wrapper, CC BY 4.0).  Needs lp_cert.py and lp_cert2.py of 587b in the
same directory (unchanged).

Claim checked: for every (lam, h1, h2, h3) with h_k >= HMIN that is NOT in the window
  W = { 0.96 <= lam <= 0.99,  0.76 <= lam*h_k <= 0.83 (k = 1,2,3) }
the layer-pair relaxation bound of 587b, with ALL three adjacent pairs minimised over
every lateral offset (class 'all'), exceeds TARGET.  Boxes contained in W are skipped;
the containment test is exact (fractions).  Inside W, record 4eb3 (Damboeck's stacking
estimate) is used instead.

usage: win_cert.py HMIN TARGET NPROC OUT.json        (rigorous run)
       win_cert.py preview                           (float scan of the relaxed bound)
"""
import sys, os, json, math, time, itertools
from fractions import Fraction as Fr
import numpy as np
import lp_cert as L
import lp_cert2 as L2

W_LAM = (Fr(96, 100), Fr(99, 100))
W_H = (Fr(76, 100), Fr(83, 100))


def in_window(b):
    """exact test that the closed box b = [l0,l1,h10,h11,h20,h21,h30,h31] lies in W."""
    l0, l1 = Fr(b[0]), Fr(b[1])
    if l0 < W_LAM[0] or l1 > W_LAM[1]:
        return False
    for k in range(3):
        h0, h1 = Fr(b[2 + 2 * k]), Fr(b[3 + 2 * k])
        if l0 * h0 < W_H[0] or l1 * h1 > W_H[1]:
            return False
    return True


class WinSolver(L2.Solver2):
    def __init__(self, hmin, target):
        super().__init__('all', 0.0, hmin, target)
        self.nwin = 0

    def box_lb(self, lb):
        if in_window(lb):
            self.nwin += 1
            return math.inf, math.inf
        return super().box_lb(lb)


_S = {}


def worker(args):
    hmin, target, roots, tlimit, minw, out, idx = args
    if 'S' not in _S:
        _S['S'] = WinSolver(hmin, target)
    S = _S['S']
    S.nwin = 0
    fin = [r for r in roots if not r[-1]]
    inf = [r for r in roots if r[-1]]
    r = S.run([x[0] for x in fin], tlimit, minw)
    r['nwin'] = S.nwin
    if inf:   # some h_k in [ZP, inf): such boxes are never inside W; zeroth-order solver of 587b
        r0 = S.base.run([x[0] for x in inf], tlimit)
        r['done'] = r['done'] and r0['done']; r['nbox'] += r0['nbox']; r['left'] += r0['left']
        r['minlb'] = min(r['minlb'], r0['minlb']); r['surv'] += [['inf'] + s for s in r0['surv']]
    json.dump(r, open('%s.chunk%04d' % (out, idx), 'w'))
    print('chunk', idx, r['done'], r['nbox'], r['nwin'], r['minlb'], flush=True)
    return r


def preview():
    """float scan: value of the relaxed bound at points (centre value of box_lb1 on a
    degenerate box) on the faces of W, minimised by Nelder-Mead.  Not part of the proof."""
    from scipy.optimize import minimize
    S = WinSolver(0.625, -8.611063548223)

    def R(l, h):
        return S.box_lb1([l, l, h[0], h[0], h[1], h[1], h[2], h[2]])[1]
    lam_s, h_s = 0.971273859, 0.792930158 / 0.971273859
    print('relaxed bound at HCP point', R(lam_s, [h_s] * 3), flush=True)
    faces = [('lam', 0.96), ('lam', 0.99), ('h1', 0.76), ('h1', 0.83)]
    for name, v in faces:
        if name == 'lam':
            f = lambda x: R(v, x)
            x0 = [0.79 / v] * 3
        else:
            f = lambda x: R(x[0], [v / x[0], x[1], x[2]])
            x0 = [lam_s, h_s, h_s]
        r = minimize(f, x0, method='Nelder-Mead', options=dict(xatol=1e-5, fatol=1e-8, maxfev=400))
        print(name, v, 'min relaxed bound %.9f at' % r.fun, np.round(r.x, 6).tolist(), flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'preview':
        preview(); sys.exit()
    hmin, target = float(sys.argv[1]), float(sys.argv[2])
    nproc = int(sys.argv[3]); out = sys.argv[4]
    tlimit = float(os.environ.get('TLIMIT', '100000'))
    minw = float(os.environ.get('MINW', '2e-5'))
    nl = int(os.environ.get('NL', '256'))
    S = WinSolver(hmin, target)
    B = S.base
    info = dict(cls='all', window=dict(lam=[0.96, 0.99], lam_h=[0.76, 0.83]), hmin=hmin,
                target=target, lam0=S.lam0, lam1=S.lam1, ZP=S.ZP, Qmax=B.Qm, Ptri_lo=B.Pt,
                C12_ZP=B.C12, C6_ZP=B.C6, C12_2h=S.Cp12, C6_2h=S.Cp6, K=B.K, N=L.N,
                nmax=S.nmax, minw=minw)
    print(json.dumps(info), flush=True)
    roots = []
    lev_l = int(round(math.log2(B.Nl))) - int(round(math.log2(nl)))
    full = (int(round(math.log2(B.Nz))), 0)
    for li in range(nl):
        l0, l1 = B.lr(lev_l, li)
        for combo in itertools.product([0, 1], repeat=3):
            if sum(combo) == 0:
                roots.append(([l0, l1, hmin, S.ZP, hmin, S.ZP, hmin, S.ZP], False))
            else:
                roots.append(((lev_l, li, [None if c else full for c in combo]), True))
    nch = int(os.environ.get('NCH', str(len(roots))))
    chunks = [roots[i::nch] for i in range(nch)]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(nproc) as p:
        res = p.map(worker, [(hmin, target, c, tlimit, minw, out, ci) for ci, c in enumerate(chunks)], chunksize=1)
    tot = dict(done=all(r['done'] for r in res), nbox=sum(r['nbox'] for r in res),
               nwin=sum(r['nwin'] for r in res), left=sum(r['left'] for r in res),
               minlb=min(r['minlb'] for r in res), nsurv=sum(len(r['surv']) for r in res),
               time=time.time() - t0)
    surv = [s for r in res for s in r['surv']]
    print(json.dumps(tot), flush=True)
    json.dump(dict(info=info, result=tot, surv=surv), open(out, 'w'))
