"""Floating-point checks (not proofs) of two steps used for 3-atom layered cells.

(A) The N = 3 separable majorant used in record 2f9c (evidence 2):
        -E  <=  (1/3) sum_j B(p_j, h_j),
    B(p,h) = P0 + P1(p,h) + S+(2h) + sum_{n>=3} S(nh)  (definitions of record 0d11).
    Checked on random 3-layer stacks with gaps in [0.54, 1.35], on 9R, FCC, and by
    minimising the slack (1/3) sum B - (-E) with Nelder-Mead.
(B) The three-step comparison of record 6f33:
        A [E - (1/3) sum_j E_B(p_j,h_j)]  >=  cS * S + cD * Dm,
    evaluated on the 9R family and on all 27 hollow-site step patterns of the
    triangular lattice, with cS, cD of the b-slice from 6f33's table.
(C) The kernel-swap remark in 2f9c (rectangular lattice a=0.75, b=1.6, height 1.08).

All sums are my own direct lattice sums: in-plane disc |y| <= RD plus the continuum
tail beyond it; for layer heights >= 3 only the continuum term; layers beyond n = NL by
the continuum term.  The omitted Fourier corrections are NOT always below 1e-9: for
b near 2 they reach a few 1e-6 (see fourier_bound.py); at the configurations reported
in n3checks_out.txt they are below 5e-9.  (Only this comment was changed after the run.)
usage: python n3checks.py NRAND SEED
"""
import sys, math
import numpy as np
from scipy.special import gammainc
from scipy.optimize import minimize, minimize_scalar

RD = 40.0
NL = 400
T = 120 ** (1 / 3)


def w(x):
    return 2 * x ** -3 - x ** -6


def wplus(x):                     # int_0^T (t^2 - t^5/120) e^{-xt} dt
    return 2 * x ** -3 * gammainc(3, x * T) - x ** -6 * gammainc(6, x * T)


class Plane:
    def __init__(self, a, b, c):
        m = (a + b - c) / 2
        self.A = math.sqrt(a * b - m * m)
        self.u = np.array([math.sqrt(a), 0.0])
        self.v = np.array([m / math.sqrt(a), self.A / math.sqrt(a)])
        G = np.array([self.u, self.v])
        n = int(RD / math.sqrt(0.75 * min(a, b))) + 3
        I, J = np.meshgrid(np.arange(-n, n + 1), np.arange(-n, n + 1), indexing='ij')
        Y = I.ravel()[:, None] * self.u + J.ravel()[:, None] * self.v
        self.Y = Y
        self.Ginv = np.linalg.inv(G)

    def wrap(self, s):
        f = s @ self.Ginv
        f = f - np.round(f)
        return f @ np.array([self.u, self.v])

    def layer(self, s, eta, kern=w, tailc=None):
        """sum_y kern(|s+y|^2+eta^2); tailc(R2, eta) = continuum integral beyond radius"""
        A = self.A
        if eta >= 3.0 and kern is w:
            return math.pi / A * (eta ** -4 - eta ** -10 / 5)
        s = self.wrap(np.asarray(s, float))
        r2 = np.einsum('ij,ij->i', self.Y + s, self.Y + s)
        r2 = r2[r2 <= RD * RD]
        if eta == 0:
            r2 = r2[r2 > 1e-12]
        x = r2 + eta * eta
        X = RD * RD + eta * eta
        if kern is w:
            tail = math.pi / A * (X ** -2 - X ** -5 / 5)
        else:                     # 2 x^-3 kernel
            tail = math.pi / A * X ** -2
        return float(kern(x).sum()) + tail


def k3(x):
    return 2 * x ** -3


def score_stack(pl, p, h):
    """-E per atom for the 3-layer cyclic stack with steps (p_j, h_j)"""
    P0 = 0.5 * pl.layer(np.zeros(2), 0.0)
    tot = 0.0
    H3 = sum(h)
    ns = np.arange(1, NL + 1)
    for i in range(3):
        sg = np.zeros(2); eta = 0.0; n = 0
        while True:                              # direct sums while eta < 3
            sg = sg + p[(i + n) % 3]; eta += h[(i + n) % 3]; n += 1
            if eta >= 3.0 or n > NL:
                break
            tot += pl.layer(sg, eta)
        # layers n.. NL with eta >= 3: continuum term (pi/A)(eta^-4 - eta^-10/5)
        m = ns[ns >= n]
        r = m % 3
        extra = np.where(r == 0, 0.0, np.where(r == 1, h[i], h[i] + h[(i + 1) % 3]))
        e = (m // 3) * H3 + extra
        tot += np.sum(math.pi / pl.A * (e ** -4 - e ** -10 / 5))
    # continuum beyond NL: average over i of sum_{n>NL} pi/A eta^-4 (eta >= NL*min h)
    tail = 0.0
    for i in range(3):
        ns2 = np.arange(NL + 1, 20 * NL)
        extra = np.where(ns2 % 3 == 0, 0.0, np.where(ns2 % 3 == 1, h[i], h[i] + h[(i + 1) % 3]))
        eta = (ns2 // 3) * H3 + extra
        tail += np.sum(math.pi / pl.A * eta ** -4)
    return P0 + (tot + tail) / 3


def score_B(pl, p, h):
    """-E_B for the ABAB crystal of step (p,h)"""
    P0 = 0.5 * pl.layer(np.zeros(2), 0.0)
    tot = 0.0
    for n in range(1, NL + 1):
        tot += pl.layer(p if n % 2 else np.zeros(2), n * h)
    ns = np.arange(NL + 1, 20 * NL)
    tot += np.sum(math.pi / pl.A * (ns * h) ** -4)
    return P0 + tot


def Bmaj(pl, p, h):
    """Bai's single-step majorant B(p,h) (definitions of record 0d11)"""
    P0 = 0.5 * pl.layer(np.zeros(2), 0.0)
    P1 = pl.layer(p, h)
    Sp = pl.layer(np.zeros(2), 2 * h, kern=wplus)
    # S+ tail beyond the disc: w+ <= 2x^-3 there, and 2x^-3 - w+ is ~x^-6; use 2x^-3 tail (upper side)
    S = 0.0
    for n in range(3, NL + 1):
        L = n * h
        S += math.pi / (pl.A * L ** 4) if L >= 3.0 else pl.layer(np.zeros(2), L, kern=k3)
    ns = np.arange(NL + 1, 20 * NL)
    S += np.sum(math.pi / (pl.A * (ns * h) ** 4))
    return P0 + P1 + Sp + S


def Sval(pl, p, h):
    """S of record 6f33 (two basis dual vectors, W(t,eta) as in 6f33's n3controls.py)"""
    S = 0.0
    for kb in (pl.Ginv[:, 0], pl.Ginv[:, 1]):
        t = np.linalg.norm(kb)
        for i in range(3):
            eta = h[i] + h[(i + 1) % 3]
            W = math.pi ** 3 * (t / eta) ** 2 / math.sqrt(t * eta) * math.exp(-2 * math.pi * t * eta)
            S += W * (1 - math.cos(2 * math.pi * kb @ (p[i] + p[(i + 1) % 3]))) / 3
    return S


# 6f33 table: b-slices and certified cS, cD (lower ends)
SLICES = [(0.855, 0.8845, 0.10566044, 0.94169429), (0.8845, 0.914, 0.097688734, 0.84033558),
          (0.914, 0.9435, 0.085266262, 0.73263804), (0.9435, 0.973, 0.068785101, 0.61843401),
          (0.973, 1.0025, 0.048608740, 0.49756504), (1.0025, 1.032, 0.025094441, 0.36988269)]


def cert_const(b):
    for lo, hi, cs, cd in SLICES:
        if lo <= b <= hi:
            return cs, cd
    return None


def tri(a):
    return Plane(a, a, a)


if __name__ == '__main__':
    NR = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]))

    print('controls: FCC and HCP as layer stacks at the best scale (crystal.py: -8.610200157, -8.611070459)')
    def fcc(sc):
        pl = tri(sc * sc); q = (pl.u + pl.v) / 3; hh = sc * math.sqrt(2 / 3)
        return -score_stack(pl, [q, q, q], [hh] * 3)
    r = minimize_scalar(fcc, bounds=(0.95, 0.99), method='bounded', options={'xatol': 1e-9})
    print('  FCC (ppp): %.9f at nn %.7f' % (r.fun, r.x))
    def hcp(v):
        sc, hh = v
        pl = tri(sc * sc); q = (pl.u + pl.v) / 3
        return -score_B(pl, q, hh)
    r = minimize(hcp, [0.9713, 0.7929], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13))
    print('  HCP (ABAB): %.9f at nn %.7f h %.7f' % (r.fun, r.x[0], r.x[1]))
    eH = r.fun
    def r9(v):
        sc, hh = v
        pl = tri(sc * sc); q = (pl.u + pl.v) / 3
        return -score_stack(pl, [q, q, -q], [hh] * 3)
    r = minimize(r9, [0.9713, 0.7929], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-13))
    print('  9R (pp-p, equal gaps): %.9f at nn %.7f h %.7f   (0022: -8.6107798792 relaxed, -8.6107795330 ideal)'
          % (r.fun, r.x[0], r.x[1]))
    sc9, h9 = r.x

    print('\n(C) kernel-swap remark of 2f9c: rectangular a=0.75, b=1.6 (c=a+b), height 1.08')
    pl = Plane(0.75, 1.6, 2.35)
    print('  layer score, offset 0: %.5f ; offset u/2: %.5f  (2f9c: 1.92045, 1.94357 with |i|,|j|<=20)'
          % (pl.layer(np.zeros(2), 1.08), pl.layer(pl.u / 2, 1.08)))

    print('\n(A) separable majorant: slack = (1/3) sum_j B(p_j,h_j) - (-E)  (must be >= 0)')
    def slack(a, b, c, f, h):
        pl = Plane(a, b, c)
        p = [fj[0] * pl.u + fj[1] * pl.v for fj in f]
        return np.mean([Bmaj(pl, p[j], h[j]) for j in range(3)]) - score_stack(pl, p, h)
    pl = tri(sc9 ** 2); q = (pl.u + pl.v) / 3
    print('  9R: slack %.6f' % slack(sc9 ** 2, sc9 ** 2, sc9 ** 2, [(1/3, 1/3), (1/3, 1/3), (-1/3, -1/3)], [h9] * 3))
    print('  FCC: slack %.6f' % slack(sc9 ** 2, sc9 ** 2, sc9 ** 2, [(1/3, 1/3)] * 3, [sc9 * math.sqrt(2/3)] * 3))
    worst = (np.inf, None); cnt = 0
    for t in range(NR):
        a = rng.uniform(0.72, 1.6); b = rng.uniform(a, 2.0); c = rng.uniform(b, a + b)
        f = rng.uniform(0, 1, (3, 2)); h = rng.uniform(0.54, 1.35, 3)
        pl = Plane(a, b, c); p = [fj[0] * pl.u + fj[1] * pl.v for fj in f]
        # separation: all cross-step squared distances >= 0.72 (179a premise)
        dmin = min(np.min(np.einsum('ij,ij->i', pl.Y + pl.wrap(p[j]), pl.Y + pl.wrap(p[j]))) + h[j] ** 2 for j in range(3))
        if dmin < 0.72:
            continue
        cnt += 1
        s = slack(a, b, c, f, h)
        if s < worst[0]:
            worst = (s, (a, b, c, f.tolist(), h.tolist()))
    print('  %d random separated stacks: min slack %.6f at %s' % (cnt, worst[0], worst[1]))
    best = np.inf
    for st in range(6):
        x0 = np.array([sc9 ** 2, sc9 ** 2, sc9 ** 2, 1/3, 1/3, 1/3, 1/3, -1/3, -1/3, h9, h9, h9]) \
            + rng.normal(0, 0.02, 12) * (st > 0)
        x0[:3] = np.sort(x0[:3])                 # keep the start feasible (a <= b <= c)
        if st >= 3:                              # starts from larger gaps, where the slack is smallest
            x0[9:] += 0.3
        def obj(x):
            a, b, c = x[:3]
            if not (0.72 <= a <= b <= c <= a + b and b <= 2.0): return 1.0
            h = x[9:]
            if h.min() < 0.54 or h.max() > 1.35: return 1.0
            return slack(a, b, c, x[3:9].reshape(3, 2), h)
        r = minimize(obj, x0, method='Nelder-Mead', options=dict(maxfev=600, xatol=1e-6, fatol=1e-9))
        best = min(best, r.fun)
        print('  NM start %d: min slack %.6f at a,b,c=%s h=%s' % (st, r.fun, np.round(r.x[:3], 4).tolist(), np.round(r.x[9:], 4).tolist()))
    print('  smallest slack found by minimisation: %.6f' % best)

    print('\n(B) three-step comparison on hollow-site patterns: ratio A*Delta/(cS S + cD Dm)')
    def comp(a, pat, h):
        pl = tri(a); q = (pl.u + pl.v) / 3
        p = [k * q for k in pat]
        E = -score_stack(pl, p, h)
        EB = np.mean([-score_B(pl, p[j], h[j]) for j in range(3)])
        cs, cd = cert_const(a)
        Dm = np.mean((np.array(h) - np.mean(h)) ** 2)
        S = Sval(pl, p, h)
        return pl.A * (E - EB), cs * S + cd * Dm, E, EB
    for a in (0.86, sc9 ** 2, 1.03):
        for h in ([h9] * 3, [0.62, 0.75, 0.90], [0.90, 0.62, 0.62]):
            if a != sc9 ** 2 and h[0] != h9: continue
            d, lb, E, EB = comp(a, (1, 1, -1), h)
            print('  9R pattern (+,+,-) a=%.5f h=%s: E=%.7f mean E_B=%.7f A*Delta=%.3e bound=%.3e ratio=%.2f'
                  % (a, np.round(h, 4).tolist(), E, EB, d, lb, d / lb if lb > 0 else np.inf))
    worst = (np.inf, None)
    for k0 in (-1, 0, 1):
        for k1 in (-1, 0, 1):
            for k2 in (-1, 0, 1):
                for h in ([h9] * 3, list(rng.uniform(0.62, 0.90, 3))):
                    d, lb, E, EB = comp(sc9 ** 2, (k0, k1, k2), h)
                    rt = d / lb if lb > 1e-14 else (np.inf if d >= -1e-9 else -np.inf)
                    if rt < worst[0]:
                        worst = (rt, ((k0, k1, k2), np.round(h, 4).tolist(), d, lb))
    print('  27 patterns x 2 gap choices at a=%.5f: min ratio %.3f at %s' % (sc9 ** 2, worst[0], worst[1]))
    best = (np.inf, None)
    for st in range(6):
        a0 = [0.86, sc9 ** 2, 1.03][st % 3]
        x0 = np.array([1/3, 1/3, 1/3, 1/3, -1/3, -1/3, 0, 0, 0]) + rng.normal(0, 0.03, 9)
        def obj(x):
            pl = tri(a0); p = [x[2*j] * pl.u + x[2*j+1] * pl.v for j in range(3)]
            h = 0.62 + 0.28 * (np.sin(x[6:]) + 1) / 2
            cs, cd = cert_const(a0)
            lb = cs * Sval(pl, p, h) + cd * np.mean((h - h.mean()) ** 2)
            if lb < 1e-12: return 1e3
            E = -score_stack(pl, p, h); EB = np.mean([-score_B(pl, p[j], h[j]) for j in range(3)])
            return pl.A * (E - EB) / lb
        r = minimize(obj, x0, method='Nelder-Mead', options=dict(maxfev=500, xatol=1e-6, fatol=1e-6))
        if r.fun < best[0]: best = (r.fun, (a0, np.round(r.x, 4).tolist()))
        print('  NM start %d (a=%.4f, from 9R): min ratio %.3f' % (st, a0, r.fun))
    print('  smallest ratio by minimisation: %.3f (a value < 1 would contradict 6f33)' % best[0])
