#!/usr/bin/env python3
"""Rigorous layer-pair relaxation bound for 3-layer-period stackings of identical
triangular layers (see the record for the statement).  Self-written, CC BY 4.0.

Family: x0=(0,0,0), x1=(s1,h1), x2=(s1+s2,h1+h2), period c=(s1+s2+s3,h1+h2+h3),
layer lattice T = Z e1 + Z e2 (spacing 1), whole arrangement scaled by lam.
Per-atom energy (each pair once):
  E(lam) = e_tri(lam) + (1/3) sum_{i=0..2} sum_{n>=1} I(off_{i,n}, zeta_{i,n}, lam),
  I(s,z,lam) = sum_{t in T} phi(lam^2(|t+s|^2+z^2)),  phi(q)=q^-6-2q^-3.
Relaxation: every far pair (n>=2) is bounded by min over s; adjacent pairs 1,2 by min
over all s; adjacent pair 3 by min over the class 'on' (|s - T| <= sig) or
'out' (distance >= sig from every hollow site) or 'all'.

Rounding: all lattice-sum work is IEEE double with an a-priori error budget
(see SLOP below); constants pi, sqrt3, 1/sqrt3 enter only through directed
rational bounds.  The Poisson-correction constant is computed with mpmath.iv.

usage: lp_cert.py CLASS SIG HMIN TARGET NPROC OUT.json
"""
import sys, math, json, time, os
import numpy as np

N = 10
_ii, _jj = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing='ij')
II = _ii.ravel().astype(np.float64)[None, :]
JJ = _jj.ravel().astype(np.float64)[None, :]
PI_HI = 3.1415926536
PI_LO = 3.1415926535
A_LO = 0.86602540378      # sqrt(3)/2 = 0.866025403784...
A_HI = 0.86602540379
RHO0_HI = 0.5773502692    # 1/sqrt(3) = 0.577350269189...
R_LO = 0.86602540378 * N  # every omitted lattice point has |p| >= (sqrt3/2) N
U0 = R_LO - 2 * RHO0_HI
QS_LO, QS_HI = 1.2050, 1.2052          # (7/4)^(1/3) = 1.20507...
PHI1MAX = (18.0 / 7.0) / (QS_LO * QS_LO * QS_LO * QS_LO) * (1 + 1e-9)   # max of phi' = (18/7) q*^-4
REL = 1e-13               # relative widening of computed q-ranges
SLOPF = 1e-12             # relative budget for float sums (see record)


def ipw(x, n):
    """x**n for integer n>=1 by repeated multiplication (each op IEEE-rounded)."""
    r = x
    for _ in range(n - 1):
        r = r * x
    return r


def ip(x, n):
    """x**(-n), n>=1."""
    return 1.0 / ipw(x, n)


def phi(q):
    q3 = q * q * q
    return 1.0 / (q3 * q3) - 2.0 / q3


def dphi(q):
    q2 = q * q
    q4 = q2 * q2
    return 6.0 / q4 - 6.0 / (q4 * q2 * q)


def absphi(q):
    q3 = q * q * q
    return 1.0 / (q3 * q3) + 2.0 / q3


def Qf(x, y):
    return x * x + x * y + y * y


def tail6(z):
    """upper bound of sum over omitted lattice points of (|p|^2+z^2)^-3."""
    return (2 * PI_HI / A_LO) * 0.25 * ip(U0 * U0 + z * z, 2) * (1 + RHO0_HI / U0) * (1 + 1e-12)


def iprod(a0, a1, b0, b1):
    p = [a0 * b0, a0 * b1, a1 * b0, a1 * b1]
    lo = np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))
    hi = np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))
    return lo, hi


def eval_boxes(a0, a1, b0, b1, z0, z1, l0, l1):
    """Arrays of shape (B,1).  Returns LB (rigorous lower bound of I over the box),
    UBc (float value at the centre), err_s, err_zl."""
    x0 = II + a0; x1 = II + a1; y0 = JJ + b0; y1 = JJ + b1
    Qmax = np.maximum(np.maximum(Qf(x0, y0), Qf(x0, y1)), np.maximum(Qf(x1, y0), Qf(x1, y1)))
    e1 = Qf(x0, np.clip(-x0 / 2, y0, y1)); e2 = Qf(x1, np.clip(-x1 / 2, y0, y1))
    e3 = Qf(np.clip(-y0 / 2, x0, x1), y0); e4 = Qf(np.clip(-y1 / 2, x0, x1), y1)
    inside = (x0 <= 0) & (x1 >= 0) & (y0 <= 0) & (y1 >= 0)
    Qmin = np.where(inside, 0.0, np.minimum(np.minimum(e1, e2), np.minimum(e3, e4)))
    qlo = (l0 * l0) * (Qmin + z0 * z0) * (1 - REL)
    qhi = (l1 * l1) * (Qmax + z1 * z1) * (1 + REL)
    # zeroth order: per-term minimum of phi on [qlo,qhi]
    pm = phi(np.clip(1.0, qlo, qhi))
    L0 = pm.sum(axis=1) - SLOPF * np.abs(pm).sum(axis=1)
    # first order (mean value form)
    ac = 0.5 * (a0 + a1); bc = 0.5 * (b0 + b1); zc = 0.5 * (z0 + z1); lc = 0.5 * (l0 + l1)
    xc = II + ac; yc = JJ + bc
    qc = (lc * lc) * (Qf(xc, yc) + zc * zc)
    Ic = phi(qc).sum(axis=1)
    slop = SLOPF * absphi(qc).sum(axis=1)
    d1 = dphi(qlo); d2 = dphi(qhi)
    dlo = np.minimum(d1, d2)
    dhi = np.where((qlo <= QS_HI) & (qhi >= QS_LO), PHI1MAX, np.maximum(d1, d2))
    dmag = np.maximum(np.abs(dlo), np.abs(dhi))
    dlo = dlo - SLOPF * dmag; dhi = dhi + SLOPF * dmag
    L2lo, L2hi = l0 * l0, l1 * l1
    parts = []
    # d/da: lam^2 (2x+y);  d/db: lam^2 (x+2y);  d/dz: 2 lam^2 z;  d/dlam: 2 lam (Q+z^2)
    for (g0, g1) in (((2 * x0 + y0), (2 * x1 + y1)), ((x0 + 2 * y0), (x1 + 2 * y1))):
        c0, c1 = iprod(L2lo, L2hi, g0, g1)
        parts.append(iprod(dlo, dhi, c0, c1))
    parts.append(iprod(dlo, dhi, 2 * L2lo * z0, 2 * L2hi * z1))
    parts.append(iprod(dlo, dhi, 2 * l0 * (Qmin + z0 * z0), 2 * l1 * (Qmax + z1 * z1)))
    hws = [0.5 * (a1 - a0), 0.5 * (b1 - b0), 0.5 * (z1 - z0), 0.5 * (l1 - l0)]
    errs = []
    for (plo, phi_), hw in zip(parts, hws):
        slo = plo.sum(axis=1); shi = phi_.sum(axis=1)
        m = np.maximum(np.abs(slo), np.abs(shi)) * (1 + 1e-12) + SLOPF * (np.abs(plo) + np.abs(phi_)).sum(axis=1)
        errs.append(m * (hw[:, 0] * (1 + 1e-9) + 1e-15))
    L1 = Ic - slop - sum(errs)
    LB = np.maximum(L0, L1)
    # omitted lattice points: attraction only
    LB = LB - 2.0 * ip(l0[:, 0], 6) * tail6(z0[:, 0]) * (1 + 1e-12)
    return LB, Ic, errs[0] + errs[1], errs[2] + errs[3]


def keep_tri(a0, a1, b0, b1):
    # fundamental triangle of p6m: b>=0, a>=b, a+b/2<=1/2 (conservative test)
    return (a1 >= b0) & (a0 + 0.5 * b0 <= 0.5)


def keep_cls(a0, a1, b0, b1, cls, sig):
    if cls == 'all':
        return np.ones(a0.shape, bool)
    if cls == 'on':     # box meets |s| <= sig
        x0, x1, y0, y1 = a0, a1, b0, b1
        e = np.minimum(np.minimum(Qf(x0, np.clip(-x0 / 2, y0, y1)), Qf(x1, np.clip(-x1 / 2, y0, y1))),
                       np.minimum(Qf(np.clip(-y0 / 2, x0, x1), y0), Qf(np.clip(-y1 / 2, x0, x1), y1)))
        ins = (x0 <= 0) & (x1 >= 0) & (y0 <= 0) & (y1 >= 0)
        qmin = np.where(ins, 0.0, e)
        return qmin <= sig * sig * (1 + 1e-9) + 1e-15
    if cls == 'out':    # box meets |s - hollow| >= sig, hollow=(1/3,1/3)
        h = 1.0 / 3.0
        qmax = np.maximum(np.maximum(Qf(a0 - h, b0 - h), Qf(a0 - h, b1 - h)),
                          np.maximum(Qf(a1 - h, b0 - h), Qf(a1 - h, b1 - h)))
        return qmax >= sig * sig * (1 - 1e-9) - 1e-15
    raise ValueError(cls)


def cell_lb(z0, z1, l0, l1, cls, sig, tol=1e-4, maxdepth=9):
    """rigorous lower bound of min I over s in class, z in [z0,z1], lam in [l0,l1]."""
    na, nb = 6, 4
    A0 = np.repeat(np.arange(na) * (0.5 / na), nb); B0 = np.tile(np.arange(nb) * ((1 / 3) / nb), na)
    A1 = A0 + 0.5 / na; B1 = B0 + (1 / 3) / nb
    A1[np.arange(na * nb) // nb == na - 1] = 0.5
    B1[np.arange(na * nb) % nb == nb - 1] = 1.0 / 3.0 + 1e-15
    m = keep_tri(A0, A1, B0, B1) & keep_cls(A0, A1, B0, B1, cls, sig)
    A0, A1, B0, B1 = A0[m], A1[m], B0[m], B1[m]
    depth = 0
    final = []
    best_ub = np.inf
    while len(A0):
        n = len(A0)
        col = lambda v: np.full((n, 1), v)
        LB, UB, es, ezl = eval_boxes(A0[:, None], A1[:, None], B0[:, None], B1[:, None],
                                     col(z0), col(z1), col(l0), col(l1))
        best_ub = min(best_ub, UB.min())
        ref = (LB < best_ub - tol) & (es > np.maximum(tol / 4, 0.5 * ezl)) & (depth < maxdepth)
        final.append(LB[~ref])
        if not ref.any():
            break
        a0, a1, b0, b1 = A0[ref], A1[ref], B0[ref], B1[ref]
        am = 0.5 * (a0 + a1); bm = 0.5 * (b0 + b1)
        A0 = np.concatenate([a0, am, a0, am]); A1 = np.concatenate([am, a1, am, a1])
        B0 = np.concatenate([b0, b0, bm, bm]); B1 = np.concatenate([bm, bm, b1, b1])
        m = keep_tri(A0, A1, B0, B1) & keep_cls(A0, A1, B0, B1, cls, sig)
        A0, A1, B0, B1 = A0[m], A1[m], B0[m], B1[m]
        depth += 1
    return float(np.concatenate(final).min())


def etri_lb(l0, l1):
    Q = Qf(II, JJ)[0]
    Q = Q[Q > 0][None, :]
    qlo = l0 * l0 * Q * (1 - REL); qhi = l1 * l1 * Q * (1 + REL)
    pm = phi(np.clip(1.0, qlo, qhi))
    L0 = pm.sum() - SLOPF * np.abs(pm).sum()
    lc = 0.5 * (l0 + l1)
    qc = lc * lc * Q
    d1 = dphi(qlo); d2 = dphi(qhi)
    dlo = np.minimum(d1, d2)
    dhi = np.where((qlo <= QS_HI) & (qhi >= QS_LO), PHI1MAX, np.maximum(d1, d2))
    plo, phi_ = iprod(dlo, dhi, 2 * l0 * Q, 2 * l1 * Q)
    m = max(abs(plo.sum()), abs(phi_.sum())) * (1 + 1e-12) + SLOPF * (np.abs(plo) + np.abs(phi_)).sum()
    L1 = phi(qc).sum() - SLOPF * absphi(qc).sum() - m * (0.5 * (l1 - l0) * (1 + 1e-9) + 1e-15)
    return 0.5 * (max(L0, L1) - 2.0 * ip(l0, 6) * tail6(0.0) * (1 + 1e-12))


def poisson_consts(Z, hmin):
    """C12, C6 with |I - MF| <= lam^-12 C12 + 2 lam^-6 C6 for z >= Z (any s);
    returns per-atom total factor K = 1/(1-exp(-2 pi hmin)) as well."""
    from mpmath import iv
    iv.dps = 30
    pi = iv.pi
    A = iv.sqrt(3) / 2
    Z = iv.mpf(Z)
    C12 = iv.mpf(0); C6 = iv.mpf(0)
    for n in range(1, 40):
        k = 2 * pi * n
        x = k * Z
        Kb5 = iv.sqrt(pi / (2 * x)) * iv.exp(-x + iv.mpf(25) / (2 * x))
        Kb2 = iv.sqrt(pi / (2 * x)) * iv.exp(-x + iv.mpf(4) / (2 * x))
        C12 += 6 * n * pi * k ** 5 * Kb5 / (1920 * Z ** 5)
        C6 += 6 * n * pi * k ** 2 * Kb2 / (4 * Z ** 2)
    # remainder n>=40 is < 1e-300 relative; bound it generously
    C12 = C12 / A * (1 + iv.mpf('1e-20')); C6 = C6 / A * (1 + iv.mpf('1e-20'))
    K = 1 / (1 - iv.exp(-2 * pi * iv.mpf(hmin)))
    return float(C12.b), float(C6.b), float(K.b)


def qmax_bound(hmin):
    """upper bound of Q=(1/2) sum |d|^-6 per atom over the family (lam=1)."""
    Q = Qf(II, JJ)[0]
    Q = Q[Q > 0]
    qtri = 0.5 * (ip(Q, 3).sum() * (1 + 1e-12) + tail6(0.0))
    ptri_lo = 0.5 * ip(Q, 6).sum() * (1 - 1e-12)

    def C(z):  # Voronoi bound of S6(s,z), any s
        return (PI_HI * RHO0_HI * RHO0_HI * ip(z, 6) + PI_HI * ip(z, 4) / 2
                + (3 * PI_HI * PI_HI / 8) * RHO0_HI * ip(z, 5)) / A_LO * (1 + 1e-12)
    s = sum(C(n * hmin) for n in range(1, 20001))
    s += (PI_HI / 2 + 3 * PI_HI * PI_HI / 8 * RHO0_HI + PI_HI * RHO0_HI * RHO0_HI) / A_LO * ip(hmin, 4) * ip(20000.0, 3) / 3 * 3 * (1 + 1e-9)
    return (qtri + s) * (1 + 1e-10), ptri_lo


class Solver:
    def __init__(self, cls, sig, hmin, target, kz=9, kl=9, ZP=None, lam0=None, lam1=None):
        self.cls, self.sig, self.hmin, self.target = cls, sig, hmin, target
        Qm, Pt = qmax_bound(hmin)
        # lam >= lam1: E >= -2 lam^-6 Qmax >= -8 ;  lam <= lam0: E >= Pt x^2 - 2 Qm x >= 0
        self.Qm, self.Pt = Qm, Pt
        self.lam1 = lam1 or (2 * Qm / 8.0) ** (1 / 6) * (1 + 1e-9)
        self.lam0 = lam0 or (2 * Qm / Pt) ** (-1 / 6) * (1 - 1e-9)
        # exact-multiplication checks of the two scale cut-offs
        assert 2 * Qm * ip(self.lam1, 6) * (1 + 1e-12) <= 8.0
        assert ip(self.lam0, 6) * (1 - 1e-12) >= 2 * Qm / Pt * (1 + 1e-12)
        self.Nz = 2 ** kz; self.Nl = 2 ** kl
        self.ZP = ZP or 2.2
        self.wz = (self.ZP - hmin) / self.Nz
        self.wl = (self.lam1 - self.lam0) / self.Nl
        self.C12, self.C6, self.K = poisson_consts(self.ZP, hmin)
        self.memo = {}
        self.etm = {}
        self.ncell = 0

    def zr(self, lev, idx):
        w = self.wz * 2 ** lev
        return self.hmin + idx * w, self.hmin + (idx + 1) * w

    def lr(self, lev, idx):
        w = self.wl * 2 ** lev
        return self.lam0 + idx * w, self.lam0 + (idx + 1) * w

    def T(self, cls, zl, zi, ll, li):
        key = (cls, zl, zi, ll, li)
        v = self.memo.get(key)
        if v is None:
            z0, z1 = self.zr(zl, zi); l0, l1 = self.lr(ll, li)
            v = cell_lb(z0, z1, l0, l1, cls, self.sig)
            self.memo[key] = v
            self.ncell += 1
        return v

    def E3(self, ll, li):
        key = (ll, li)
        v = self.etm.get(key)
        if v is None:
            v = etri_lb(*self.lr(ll, li)); self.etm[key] = v
        return v

    def Trange(self, cls, zlo, zhi, ll, li):
        """lower bound of min I over z in [zlo,zhi] (zhi may be inf), any s in class."""
        l0 = self.lr(ll, li)[0]
        vals = []
        if zhi > self.ZP:
            vals.append(-(PI_HI / A_LO) * ip(l0, 6) * ip(max(zlo, self.ZP), 4) * (1 + 1e-12))
        if zlo < self.ZP:
            c0 = int(math.floor((zlo - self.hmin) / self.wz + 1e-9))
            c1 = int(math.ceil((min(zhi, self.ZP) - self.hmin) / self.wz - 1e-9))
            c0 = max(c0, 0); c1 = min(max(c1, c0 + 1), self.Nz)
            # cover [c0,c1) with dyadic cells no finer than the lam level
            lev = 0
            while (c1 - c0) > 2 * 2 ** lev and 2 ** (lev + 1) <= self.Nz:
                lev += 1
            lev = max(lev, 0)
            w = 2 ** lev
            for b in range(c0 // w, (c1 - 1) // w + 1):
                vals.append(self.T(cls, lev, b, ll, li))
        return min(vals)

    def box_lb(self, ll, li, H):
        """H: list of 3 (lev, idx) or None for [ZP, inf)."""
        hr = []
        for h in H:
            if h is None:
                hr.append((self.ZP, math.inf))
            else:
                hr.append(self.zr(*h))
        l0, l1 = self.lr(ll, li)
        tot = self.E3(ll, li)
        adj = 0.0
        for k in range(3):
            cls = self.cls if k == 2 else 'all'
            if H[k] is None:
                adj += self.Trange(cls, self.ZP, math.inf, ll, li)
            else:
                adj += self.T(cls, H[k][0], H[k][1], ll, li) if cls != 'all' or True else 0
        far = 0.0
        nmax = 90
        for i in range(3):
            zlo = hr[i][0]; zhi = hr[i][1]
            for n in range(2, nmax + 1):
                k = (i + n - 1) % 3
                zlo += hr[k][0]; zhi += hr[k][1]
                if zlo >= self.ZP:
                    far += -(PI_HI / A_LO) * ip(l0, 6) * ip(zlo, 4) * (1 + 1e-12)
                else:
                    far += self.Trange('all', zlo, zhi, ll, li)
        hm = min(r[0] for r in hr)
        tailn = -(PI_HI / A_LO) * ip(l0, 6) * ip(hm, 4) * ip(float(nmax), 3) / 3 * 3 * (1 + 1e-9)
        corr = (ip(l0, 12) * self.C12 + 2 * ip(l0, 6) * self.C6) * self.K * (1 + 1e-12)
        return tot + (adj + far + tailn) / 3.0 - corr

    def run(self, jobs, tlimit):
        """jobs: list of (ll, li, H) root boxes."""
        stack = list(jobs)
        minlb = math.inf
        nbox = 0
        surv = []
        t0 = time.time()
        while stack:
            if time.time() - t0 > tlimit:
                return dict(done=False, nbox=nbox, left=len(stack), minlb=minlb, surv=surv)
            ll, li, H = stack.pop()
            lb = self.box_lb(ll, li, H)
            nbox += 1
            if lb > self.target:
                minlb = min(minlb, lb)
                continue
            # split: choose dimension
            l0, l1 = self.lr(ll, li)
            cands = []
            if ll > 0:
                cands.append((4.0 * (l1 - l0), 'l'))
            for k in range(3):
                if H[k] is not None and H[k][0] > 0:
                    cands.append((self.wz * 2 ** H[k][0], k))
            if not cands:
                surv.append([ll, li, H, lb])
                minlb = min(minlb, lb)
                continue
            _, d = max(cands, key=lambda c: c[0])
            if d == 'l':
                stack.append((ll - 1, 2 * li, H)); stack.append((ll - 1, 2 * li + 1, H))
            else:
                lev, idx = H[d]
                for c in (2 * idx, 2 * idx + 1):
                    H2 = list(H); H2[d] = (lev - 1, c); stack.append((ll, li, H2))
        return dict(done=True, nbox=nbox, left=0, minlb=minlb, surv=surv)


def roots(S, nsplit):
    """root boxes: lam split into nsplit dyadic parts; each h either full grid or INF."""
    import itertools
    lev_l = int(round(math.log2(S.Nl))) - int(round(math.log2(nsplit)))
    full = (int(round(math.log2(S.Nz))), 0)
    out = []
    for li in range(nsplit):
        for combo in itertools.product([full, None], repeat=3):
            out.append((lev_l, li, list(combo)))
    return out


def worker(args):
    cls, sig, hmin, target, jobs, tlimit, kz, kl = args
    S = Solver(cls, sig, hmin, target, kz, kl)
    jobs = [(a, b, [tuple(h) if h is not None else None for h in H]) for a, b, H in jobs]
    r = S.run(jobs, tlimit)
    r['ncell'] = S.ncell
    return r


if __name__ == '__main__':
    cls, sig, hmin, target = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    nproc = int(sys.argv[5]); out = sys.argv[6]
    tlimit = float(os.environ.get('TLIMIT', '3000'))
    kz = int(os.environ.get('KZ', '9')); kl = int(os.environ.get('KL', '9'))
    S = Solver(cls, sig, hmin, target, kz, kl)
    info = dict(cls=cls, sig=sig, hmin=hmin, target=target, lam0=S.lam0, lam1=S.lam1, ZP=S.ZP,
                Nz=S.Nz, Nl=S.Nl, wz=S.wz, wl=S.wl, Qmax=S.Qm, Ptri_lo=S.Pt,
                C12=S.C12, C6=S.C6, K=S.K, N=N)
    print(json.dumps(info), flush=True)
    R = roots(S, 32)
    # interleave so each process gets a mix
    chunks = [R[i::nproc * 4] for i in range(nproc * 4)]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(nproc) as p:
        res = p.map(worker, [(cls, sig, hmin, target, c, tlimit, kz, kl) for c in chunks], chunksize=1)
    tot = dict(done=all(r['done'] for r in res), nbox=sum(r['nbox'] for r in res),
               ncell=sum(r['ncell'] for r in res), left=sum(r['left'] for r in res),
               minlb=min(r['minlb'] for r in res), nsurv=sum(len(r['surv']) for r in res),
               time=time.time() - t0)
    surv = [s for r in res for s in r['surv']]
    print(json.dumps(tot), flush=True)
    json.dump(dict(info=info, result=tot, surv=surv), open(out, 'w'))
