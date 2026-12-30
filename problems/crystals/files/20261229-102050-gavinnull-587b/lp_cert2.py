#!/usr/bin/env python3
"""Second-order-accurate version of the layer-pair relaxation bound (self-written, CC BY 4.0).

For an outer box B (lam, h1, h2, h3) with centre c the bound is
  F(c) - sum_d hw_d * max|Gamma_d|  - (constant tails),
  F = e_tri(lam) + (1/3)[ m_1(h1,lam) + m_2(h2,lam) + m_3(h3,lam) + sum_far MF(zeta,lam) ],
where m_k(z,lam) = min over the class of s of the truncated layer sum, and Gamma_d is the
interval sum of the gradient enclosures of all terms (for m_k: of I at every s that can be
an argmin somewhere in B).  Far pairs (n>=2) use I >= MF - Poisson bound.
Boxes with some h_k >= ZP use the zeroth-order bound of lp_cert.py.

usage: lp_cert2.py CLASS SIG HMIN TARGET NPROC OUT.json
"""
import sys, math, json, time, os, itertools
import numpy as np
import lp_cert as L
from lp_cert import (ip, ipw, II, JJ, Qf, phi, dphi, absphi, iprod, tail6, keep_tri, keep_cls,
                     PI_HI, PI_LO, A_LO, A_HI, REL, SLOPF, QS_LO, QS_HI, PHI1MAX)

KLO, KHI = PI_LO / A_HI, PI_HI / A_LO      # bounds of pi/A


def ev(a0, a1, b0, b1, z0, z1, l0, l1):
    """truncated sum (no omitted tail).  shapes (B,1).  returns LB, Ic+slop (upper value at
    centre), gradient intervals (lo,hi) for z and lam, and s-part / zl-part of the error."""
    x0 = II + a0; x1 = II + a1; y0 = JJ + b0; y1 = JJ + b1
    Qmax = np.maximum(np.maximum(Qf(x0, y0), Qf(x0, y1)), np.maximum(Qf(x1, y0), Qf(x1, y1)))
    e1 = Qf(x0, np.clip(-x0 / 2, y0, y1)); e2 = Qf(x1, np.clip(-x1 / 2, y0, y1))
    e3 = Qf(np.clip(-y0 / 2, x0, x1), y0); e4 = Qf(np.clip(-y1 / 2, x0, x1), y1)
    inside = (x0 <= 0) & (x1 >= 0) & (y0 <= 0) & (y1 >= 0)
    Qmin = np.where(inside, 0.0, np.minimum(np.minimum(e1, e2), np.minimum(e3, e4)))
    qlo = (l0 * l0) * (Qmin + z0 * z0) * (1 - REL)
    qhi = (l1 * l1) * (Qmax + z1 * z1) * (1 + REL)
    pm = phi(np.clip(1.0, qlo, qhi))
    L0 = pm.sum(axis=1) - SLOPF * np.abs(pm).sum(axis=1)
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
    for (g0, g1) in (((2 * x0 + y0), (2 * x1 + y1)), ((x0 + 2 * y0), (x1 + 2 * y1))):
        c0, c1 = iprod(L2lo, L2hi, g0, g1)
        parts.append(iprod(dlo, dhi, c0, c1))
    parts.append(iprod(dlo, dhi, 2 * L2lo * z0, 2 * L2hi * z1))
    parts.append(iprod(dlo, dhi, 2 * l0 * (Qmin + z0 * z0), 2 * l1 * (Qmax + z1 * z1)))
    hws = [0.5 * (a1 - a0), 0.5 * (b1 - b0), 0.5 * (z1 - z0), 0.5 * (l1 - l0)]
    G = []
    errs = []
    for (plo, phi_), hw in zip(parts, hws):
        sl = SLOPF * (np.abs(plo) + np.abs(phi_)).sum(axis=1)
        slo = plo.sum(axis=1) - sl - 1e-12 * np.abs(plo.sum(axis=1))
        shi = phi_.sum(axis=1) + sl + 1e-12 * np.abs(phi_.sum(axis=1))
        G.append((slo, shi))
        errs.append(np.maximum(np.abs(slo), np.abs(shi)) * (hw[:, 0] * (1 + 1e-9) + 1e-15))
    L1 = Ic - slop - sum(errs)
    LB = np.maximum(L0, L1)
    UBv = Ic + slop + errs[2] + errs[3]          # upper bound of I(s_c, .) over the (z,lam) box
    return LB, UBv, G[2], G[3], errs[0] + errs[1], errs[2] + errs[3]


def init_sboxes(cls, sig):
    if cls == 'on' and sig == 0:
        z = np.zeros(1)
        return z, z.copy(), z.copy(), z.copy()
    na, nb = 6, 4
    A0 = np.repeat(np.arange(na) * (0.5 / na), nb); B0 = np.tile(np.arange(nb) * ((1 / 3) / nb), na)
    A1 = A0 + 0.5 / na; B1 = B0 + (1 / 3) / nb
    A1[np.arange(na * nb) // nb == na - 1] = 0.5
    B1[np.arange(na * nb) % nb == nb - 1] = 1.0 / 3.0 + 1e-15
    m = keep_tri(A0, A1, B0, B1) & keep_cls(A0, A1, B0, B1, cls, sig)
    return A0[m], A1[m], B0[m], B1[m]


def sbb(z0, z1, l0, l1, cls, sig, tol, maxdepth):
    """s-branch-and-bound for the truncated sum over s in class x (z,lam)-box.
    returns (min LB, gz_lo, gz_hi, gl_lo, gl_hi) where the gradient hull is taken over all
    final s-boxes that may contain an argmin for some (z,lam) in the box."""
    A0, A1, B0, B1 = init_sboxes(cls, sig)
    depth = 0
    fin = []
    ubmax = np.inf
    while len(A0):
        n = len(A0)
        col = lambda v: np.full((n, 1), v)
        LB, UBv, Gz, Gl, es, ezl = ev(A0[:, None], A1[:, None], B0[:, None], B1[:, None],
                                       col(z0), col(z1), col(l0), col(l1))
        ac = 0.5 * (A0 + A1); bc = 0.5 * (B0 + B1)
        # upper-bound witnesses must lie in the minimisation domain: the closed fundamental
        # triangle (b>=0, a>=b, a+b/2<=1/2) intersected with the class
        cin = (bc >= 0) & (ac >= bc) & (ac + 0.5 * bc <= 0.5 - 1e-12)
        if cls == 'on':
            cin &= Qf(ac, bc) <= sig * sig * (1 - 1e-9)
        elif cls == 'out':
            cin &= Qf(ac - 1.0 / 3.0, bc - 1.0 / 3.0) >= sig * sig * (1 + 1e-9)
        if cin.any():
            ubmax = min(ubmax, UBv[cin].min())
        ref = (LB <= ubmax) & (LB < ubmax - tol) & (es > np.maximum(tol / 4, 0.5 * ezl)) & (depth < maxdepth)
        keep = ~ref
        fin.append((LB[keep], Gz[0][keep], Gz[1][keep], Gl[0][keep], Gl[1][keep]))
        if not ref.any():
            break
        a0, a1, b0, b1 = A0[ref], A1[ref], B0[ref], B1[ref]
        am = 0.5 * (a0 + a1); bm = 0.5 * (b0 + b1)
        A0 = np.concatenate([a0, am, a0, am]); A1 = np.concatenate([am, a1, am, a1])
        B0 = np.concatenate([b0, b0, bm, bm]); B1 = np.concatenate([bm, bm, b1, b1])
        m = keep_tri(A0, A1, B0, B1) & keep_cls(A0, A1, B0, B1, cls, sig)
        A0, A1, B0, B1 = A0[m], A1[m], B0[m], B1[m]
        depth += 1
    LB = np.concatenate([f[0] for f in fin])
    cand = LB <= ubmax
    gz0 = np.concatenate([f[1] for f in fin])[cand].min(); gz1 = np.concatenate([f[2] for f in fin])[cand].max()
    gl0 = np.concatenate([f[3] for f in fin])[cand].min(); gl1 = np.concatenate([f[4] for f in fin])[cand].max()
    return float(LB.min()), gz0, gz1, gl0, gl1


Q_IN = Qf(II, JJ)[0]
Q_IN = Q_IN[Q_IN > 0][None, :]


def etri_parts(l0, l1):
    """returns (value lower bound at centre, grad interval over [l0,l1]) of
    (1/2) sum_{t!=0} phi(lam^2|t|^2) (truncated); tail added separately."""
    lc = 0.5 * (l0 + l1)
    qc = lc * lc * Q_IN
    v = 0.5 * (phi(qc).sum() - SLOPF * absphi(qc).sum())
    qlo = l0 * l0 * Q_IN * (1 - REL); qhi = l1 * l1 * Q_IN * (1 + REL)
    d1 = dphi(qlo); d2 = dphi(qhi)
    dlo = np.minimum(d1, d2)
    dhi = np.where((qlo <= QS_HI) & (qhi >= QS_LO), PHI1MAX, np.maximum(d1, d2))
    plo, ph = iprod(dlo, dhi, 2 * l0 * Q_IN, 2 * l1 * Q_IN)
    sl = SLOPF * (np.abs(plo) + np.abs(ph)).sum()
    return v, 0.5 * (plo.sum() - sl) * (1 + 1e-12 * np.sign(-plo.sum())), 0.5 * (ph.sum() + sl) * (1 + 1e-12 * np.sign(ph.sum()))


def mono(lo, hi, p):
    """interval of x^p for x in [lo,hi], lo>0, integer p."""
    a, b = ip(lo, -p), ip(hi, -p)
    return (min(a, b) * (1 - 1e-14), max(a, b) * (1 + 1e-14))


def kint(v0, v1):
    return iprod(KLO, KHI, v0, v1)


class Solver2:
    def __init__(self, cls, sig, hmin, target, ZP=2.2, nmax=90):
        self.cls, self.sig, self.hmin, self.target = cls, sig, hmin, target
        self.base = L.Solver(cls, sig, hmin, target, 9, 9, ZP)   # zeroth-order fallback
        self.lam0, self.lam1, self.ZP = self.base.lam0, self.base.lam1, ZP
        self.Cp12, self.Cp6 = self.pconsts(2 * hmin)
        self.nmax = nmax

    def pconsts(self, Z):
        # tables of rigorous per-pair Poisson constants: for zeta >= zg[g],
        # |I - MF| <= lam^-12 C12[g] + 2 lam^-6 C6[g]  (any offset s)
        from mpmath import iv
        iv.dps = 30
        pi = iv.pi; A = iv.sqrt(3) / 2; G0 = 4 * pi / iv.sqrt(3)
        self.zg = [Z + 0.005 * g for g in range(int(round((3.0 - Z) / 0.005)) + 1)]
        C12s, C6s = [], []
        for zf in self.zg:
            z = iv.mpf(zf)
            c12 = iv.mpf(0); c6 = iv.mpf(0)
            for n in range(1, 40):
                # ring 1: exactly 6 dual vectors of length G0; ring n>=2: 6n vectors, |G| >= 2 pi n
                k = G0 if n == 1 else 2 * pi * n
                x = k * z
                Kb5 = iv.sqrt(pi / (2 * x)) * iv.exp(-x + iv.mpf(25) / (2 * x))
                Kb2 = iv.sqrt(pi / (2 * x)) * iv.exp(-x + iv.mpf(4) / (2 * x))
                c12 += 6 * n * pi * k ** 5 * Kb5 / (1920 * z ** 5)
                c6 += 6 * n * pi * k ** 2 * Kb2 / (4 * z ** 2)
            C12s.append(float((c12 / A * (1 + iv.mpf('1e-20'))).b))
            C6s.append(float((c6 / A * (1 + iv.mpf('1e-20'))).b))
        self.C12s, self.C6s = C12s, C6s
        Kf = 1 / (1 - iv.exp(-2 * pi * iv.mpf(self.hmin)))
        self.Kfac = float(Kf.b)
        return C12s[-1], C6s[-1]

    def pcorr(self, zlo, l0):
        """per-pair Poisson bound for zeta >= zlo (zlo < 3)."""
        g = int(math.floor((zlo - self.zg[0]) / 0.005 + 1e-9))
        g = min(max(g, 0), len(self.zg) - 1)
        while g > 0 and self.zg[g] > zlo:
            g -= 1
        return ip(l0, 12) * self.C12s[g] + 2 * ip(l0, 6) * self.C6s[g]

    def box_lb0(self, lb):
        """cheap zeroth/first-order bound: every term minimised separately over the box."""
        l0, l1 = lb[0], lb[1]
        H = [(lb[2], lb[3]), (lb[4], lb[5]), (lb[6], lb[7])]
        tot = L.etri_lb(l0, l1)
        adj = sum(L.cell_lb(H[k][0], H[k][1], l0, l1, self.cls if k == 2 else 'all', self.sig) for k in range(3))
        far = 0.0
        corr = 0.0
        for i in range(3):
            zlo = H[i][0]
            for n in range(2, self.nmax + 1):
                k = (i + n - 1) % 3
                zlo += H[k][0]
                far += -KHI * ip(l0, 6) * ip(zlo, 4) * (1 + 1e-12)
                if zlo < 3.0:
                    corr += self.pcorr(zlo, l0) * (1 + 1e-12) / 3.0
        hm = min(h[0] for h in H)
        tailn = -KHI * ip(l0, 6) * ip(hm, 4) * ip(float(self.nmax), 3) / 3 * 3 * (1 + 1e-9)
        corr += (ip(l0, 12) * self.Cp12 + 2 * ip(l0, 6) * self.Cp6) * self.Kfac * (1 + 1e-12)
        return tot + (adj + far + tailn) / 3.0 - corr

    def box_lb(self, lb):
        """lb = [l0,l1,h10,h11,h20,h21,h30,h31] (finite)."""
        b0 = self.box_lb0(lb)
        if b0 > self.target or max(lb[1] - lb[0], lb[3] - lb[2], lb[5] - lb[4], lb[7] - lb[6]) > 0.05:
            return b0, b0
        r1, v1 = self.box_lb1(lb)
        return max(b0, r1), v1

    def box_lb1(self, lb):
        l0, l1 = lb[0], lb[1]
        H = [(lb[2], lb[3]), (lb[4], lb[5]), (lb[6], lb[7])]
        hw = [0.5 * (l1 - l0)] + [0.5 * (h[1] - h[0]) for h in H]
        lc = 0.5 * (l0 + l1); hc = [0.5 * (h[0] + h[1]) for h in H]
        # e_tri
        v, g0, g1 = etri_parts(l0, l1)
        val = v - ip(l0, 6) * tail6(0.0) * (1 + 1e-12)
        GL = [g0, g1]
        GH = [[0.0, 0.0] for _ in range(3)]
        # adjacent pairs
        for k in range(3):
            cls = self.cls if k == 2 else 'all'
            zc = hc[k]
            mc = sbb(zc, zc, lc, lc, cls, self.sig, 1e-7, 16)[0]
            _, gz0, gz1, gl0, gl1 = sbb(H[k][0], H[k][1], l0, l1, cls, self.sig, 1e-3, 8)
            val += (mc - 2.0 * ip(l0, 6) * tail6(H[k][0]) * (1 + 1e-12)) / 3.0
            GL[0] += gl0 / 3.0; GL[1] += gl1 / 3.0
            GH[k][0] += gz0 / 3.0; GH[k][1] += gz1 / 3.0
        # far pairs: I >= MF - Poisson;  MF = K (lam^-12 z^-10/5 - lam^-6 z^-4)
        corr = 0.0
        for i in range(3):
            zlo = H[i][0]; zhi = H[i][1]; zc = hc[i]
            idx = [i]
            for n in range(2, self.nmax + 1):
                k = (i + n - 1) % 3
                idx.append(k)
                zlo += H[k][0]; zhi += H[k][1]; zc += hc[k]
                if zlo < 3.0:
                    corr += self.pcorr(zlo, l0) * (1 + 1e-12) / 3.0
                # value at centre
                a12 = ip(lc, 12) * ip(zc, 10) / 5; a6 = ip(lc, 6) * ip(zc, 4)
                s = a12 - a6
                val += (KHI * s if s < 0 else KLO * s) * (1 - 1e-13 * np.sign(s)) / 3.0 - 1e-15
                # gradient intervals over box
                L12 = mono(l0, l1, -12); L13 = mono(l0, l1, -13); L6 = mono(l0, l1, -6); L7 = mono(l0, l1, -7)
                Z10 = mono(zlo, zhi, -10); Z11 = mono(zlo, zhi, -11); Z4 = mono(zlo, zhi, -4); Z5 = mono(zlo, zhi, -5)
                # d/dlam = K(-(12/5) lam^-13 z^-10 + 6 lam^-7 z^-4)
                p1 = iprod(L13[0], L13[1], Z10[0], Z10[1]); p2 = iprod(L7[0], L7[1], Z4[0], Z4[1])
                dl = kint(-2.4 * p1[1] + 6 * p2[0], -2.4 * p1[0] + 6 * p2[1])
                # d/dz = K(-2 lam^-12 z^-11 + 4 lam^-6 z^-5)
                q1 = iprod(L12[0], L12[1], Z11[0], Z11[1]); q2 = iprod(L6[0], L6[1], Z5[0], Z5[1])
                dz = kint(-2 * q1[1] + 4 * q2[0], -2 * q1[0] + 4 * q2[1])
                GL[0] += dl[0] / 3.0 * (1 + 1e-12); GL[1] += dl[1] / 3.0 * (1 + 1e-12)
                cnt = [idx.count(j) for j in range(3)]
                for j in range(3):
                    if cnt[j]:
                        GH[j][0] += cnt[j] * dz[0] / 3.0 * (1 + 1e-12)
                        GH[j][1] += cnt[j] * dz[1] / 3.0 * (1 + 1e-12)
        hm = min(h[0] for h in H)
        tailn = -KHI * ip(l0, 6) * ip(hm, 4) * ip(float(self.nmax), 3) / 3 * 3 * (1 + 1e-9)
        # Poisson: per atom <= (lam^-12 C12 + 2 lam^-6 C6)(2 hmin) * sum over pairs exp(-2pi(zeta-2hmin))
        # each i: far zetas grow by >= hmin from >= 2 hmin  -> factor K
        # all far pairs with zeta >= 3: <= U(3) * Kfac per atom (decay rate 2 pi, steps >= hmin)
        corr += (ip(l0, 12) * self.Cp12 + 2 * ip(l0, 6) * self.Cp6) * self.Kfac * (1 + 1e-12)
        val += tailn / 3.0 - corr
        hw = [v * (1 + 1e-9) + 1e-15 for v in hw]   # covers rounding of centre and half-widths
        err = hw[0] * max(abs(GL[0]), abs(GL[1])) + sum(hw[1 + k] * max(abs(GH[k][0]), abs(GH[k][1])) for k in range(3))
        return val - err * (1 + 1e-12), val

    def run(self, roots, tlimit, minw=2e-5):
        stack = list(roots)
        nbox = 0; minlb = math.inf; surv = []; t0 = time.time(); tp = t0
        while stack:
            if time.time() - tp > 300:
                tp = time.time(); print('progress', os.getpid(), nbox, len(stack), minlb, round(tp - t0), flush=True)
            if time.time() - t0 > tlimit:
                return dict(done=False, nbox=nbox, left=len(stack), minlb=minlb, surv=surv)
            b = stack.pop()
            nbox += 1
            lb, val = self.box_lb(b)
            if lb > self.target:
                minlb = min(minlb, lb); continue
            w = [4 * (b[1] - b[0]), b[3] - b[2], b[5] - b[4], b[7] - b[6]]
            d = int(np.argmax(w))
            if w[d] / (4 if d == 0 else 1) < minw:
                surv.append(b + [lb, val]); minlb = min(minlb, lb); continue
            m = 0.5 * (b[2 * d] + b[2 * d + 1])
            c1 = list(b); c1[2 * d + 1] = m
            c2 = list(b); c2[2 * d] = m
            stack.append(c1); stack.append(c2)
        return dict(done=True, nbox=nbox, left=0, minlb=minlb, surv=surv)


_SOLVERS = {}


def worker(args):
    cls, sig, hmin, target, roots, tlimit, minw, out, idx = args
    key = (cls, sig, hmin, target)
    if key not in _SOLVERS:          # one solver per process (its tables do not depend on the box)
        _SOLVERS[key] = Solver2(cls, sig, hmin, target)
    S = _SOLVERS[key]
    fin = [r for r in roots if not r[-1]]
    inf = [r for r in roots if r[-1]]
    r = S.run([x[0] for x in fin], tlimit, minw)
    # boxes with some h_k in [ZP, inf): zeroth-order solver of lp_cert
    if inf:
        r0 = S.base.run([x[0] for x in inf], tlimit)
        r['done'] = r['done'] and r0['done']; r['nbox'] += r0['nbox']; r['left'] += r0['left']
        r['minlb'] = min(r['minlb'], r0['minlb']); r['surv'] += [['inf'] + s for s in r0['surv']]
    json.dump(r, open('%s.chunk%03d' % (out, idx), 'w'))
    print('chunk', idx, r['done'], r['nbox'], r['minlb'], flush=True)
    return r


if __name__ == '__main__':
    cls, sig, hmin, target = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    nproc = int(sys.argv[5]); out = sys.argv[6]
    tlimit = float(os.environ.get('TLIMIT', '3000'))
    minw = float(os.environ.get('MINW', '2e-5'))
    nl = int(os.environ.get('NL', '64'))
    S = Solver2(cls, sig, hmin, target)
    B = S.base
    info = dict(cls=cls, sig=sig, hmin=hmin, target=target, lam0=S.lam0, lam1=S.lam1, ZP=S.ZP,
                Qmax=B.Qm, Ptri_lo=B.Pt, C12_ZP=B.C12, C6_ZP=B.C6, C12_2h=S.Cp12, C6_2h=S.Cp6, K=B.K,
                N=L.N, nmax=S.nmax, minw=minw)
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
    nch = int(os.environ.get('NCH', str(nproc * 3)))
    chunks = [roots[i::nch] for i in range(nch)]
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(nproc) as p:
        res = p.map(worker, [(cls, sig, hmin, target, c, tlimit, minw, out, ci) for ci, c in enumerate(chunks)], chunksize=1)
    tot = dict(done=all(r['done'] for r in res), nbox=sum(r['nbox'] for r in res),
               left=sum(r['left'] for r in res), minlb=min(r['minlb'] for r in res),
               nsurv=sum(len(r['surv']) for r in res), time=time.time() - t0)
    surv = [s for r in res for s in r['surv']]
    print(json.dumps(tot), flush=True)
    json.dump(dict(info=info, result=tot, surv=surv), open(out, 'w'))
