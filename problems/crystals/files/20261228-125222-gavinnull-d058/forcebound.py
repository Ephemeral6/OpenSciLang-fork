#!/usr/bin/env python3
"""Minimal-distance bound for Lennard-Jones configurations, V(r) = r^-12 - 2 r^-6,
using  (H1) force balance at x1  and  (H2) E_1 = sum_j V(|x1 - x_j|) <= -1,
where x1, x2 is a closest pair at distance a.

For m >= 0, (H1) gives  sum_j m V'(r_j) cos(theta_j) = 0  (x1 = 0, theta_j = angle(x_j, x2)), so
   E_1 = sum_j [V(r_j) - m V'(r_j) cos theta_j]
       >= V(a) + m|V'(a)| + sum_{j>=3} [V(r_j) - m |V'(r_j)|].
Weighted Blichfeldt (b(z) = (1-|z|^2/R^2)_+, R sqrt2 <= a, F = psi * b, F(r) >= -V(r) + m|V'(r)| for r >= a):
   sum_{j>=3} [-V + m|V'|](r_j) <= int psi - F(0) - F(a).
So margin := V(beta) + m|V'(beta)| + 1 - (int psi - F(0) - min_[alpha,beta] F) > 0 excludes a in [alpha, beta].

  python3 forcebound.py run   OUT.json START    # build certificates (numpy, scipy)
  python3 forcebound.py check OUT.json          # exact check, standard library only
  python3 forcebound.py check OUT.json --m0     # negative control: same certificates with m = 0
"""
import sys, json, math
from fractions import Fraction as Fr

PI_LO = Fr(314159265358979, 10**14)
PI_HI = Fr(314159265358980, 10**14)
H = Fr(1, 50)        # shell width of psi
T0 = Fr(6)           # tail psi = c s^-6 for s >= T0
DEN = 2**24

# ------------------------------------------------------------ exact polynomials (coeff lists, low first)
def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]
def pmul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                out[i + j] += x * y
    return out
def pscale(p, c): return [c * x for x in p]
def pcomp(p, q):     # p(q(r))
    out, pw = [Fr(0)], [Fr(1)]
    for c in p:
        out = padd(out, pscale(pw, c)); pw = pmul(pw, q)
    return out
def peval(p, x):
    v = Fr(0)
    for c in reversed(p): v = v * x + c
    return v

def bern_lower(poly, p, q, need_nonneg=False, depth=0, maxdepth=10):
    """Lower bound of poly on [p, q] from Bernstein coefficients; with need_nonneg, bisect
    (up to maxdepth) until every sub-interval has non-negative coefficients."""
    a = pcomp(poly, [p, q - p])
    d = len(a) - 1
    b = [sum(Fr(math.comb(j, i), math.comb(d, i)) * a[i] for i in range(j + 1)) for j in range(d + 1)]
    lb = min(b)
    if need_nonneg and lb < 0 and depth < maxdepth and b[0] >= 0 and b[-1] >= 0:
        mid = (p + q) / 2
        l1, d1 = bern_lower(poly, p, mid, True, depth + 1, maxdepth)
        l2, d2 = bern_lower(poly, mid, q, True, depth + 1, maxdepth)
        return min(l1, l2), max(d1, d2)
    return lb, depth

# ------------------------------------------------------------ radial convolution with b
# For a shell 1_[s1,s2](|y|) and r > R:  (1_shell * b)(r) = (2 pi / r) * P(r),
# P(r) = [r W(u) + X(u)]_{u=max(s1-r,-R)}^{min(s2-r,R)} / (4 R^2),
# W(u) = int (R^2-u^2)^2 du,  X(u) = int u (R^2-u^2)^2 du = -(R^2-u^2)^3/6.
def WX(R):
    R2 = R * R
    W = [Fr(0), R2 * R2, Fr(0), Fr(-2, 3) * R2, Fr(0), Fr(1, 5)]
    X = pscale(pcomp([Fr(0), Fr(0), Fr(0), Fr(1)], [R2, Fr(0), Fr(-1)]), Fr(-1, 6))
    return W, X

def shell_poly(R, s1, s2, p, q):
    """P(r) as a polynomial on a piece [p, q] containing no breakpoint s1 +- R, s2 +- R in its interior."""
    mid = (p + q) / 2
    lo_c, hi_c = s1 - mid <= -R, s2 - mid >= R
    if (-R if lo_c else s1 - mid) >= (R if hi_c else s2 - mid):
        return None
    W, X = WX(R)
    def G(U): return padd(pmul([Fr(0), Fr(1)], pcomp(W, U)), pcomp(X, U))
    Uhi = [R] if hi_c else [s2, Fr(-1)]
    Ulo = [-R] if lo_c else [s1, Fr(-1)]
    return pscale(padd(G(Uhi), pscale(G(Ulo), -1)), 1 / (4 * R * R))

def shell_b0(R, s1, s2):   # (1/4pi) int_shell b(y) dy = int_{[s1,s2] cap [0,R]} (1 - s^2/R^2) s^2 ds
    hi = min(s2, R)
    if hi <= s1: return Fr(0)
    g = lambda s: s**3 / 3 - s**5 / (5 * R * R)
    return g(hi) - g(s1)

def edges_for(R):
    n = int(math.ceil((T0 + R) / H))
    return [H * k for k in range(n + 1)]

def breakpoints(R, edges, lo, hi, extra=()):
    pts = {lo, hi}
    for s in edges:
        for x in (s - R, s + R):
            if lo < x < hi: pts.add(x)
    for x in extra:
        if lo < x < hi: pts.add(x)
    return sorted(pts)

def piece_poly(R, edges, psi, p, q):
    P = [Fr(0)]
    for k, w in enumerate(psi):
        if w == 0: continue
        s1, s2 = edges[k], edges[k + 1]
        if s2 <= p - R or s1 >= q + R: continue
        sp = shell_poly(R, s1, s2, p, q)
        if sp is not None: P = padd(P, pscale(sp, w))
    return P

def V(x): return x**-12 - 2 * x**-6
def absdV_below1(x): return 12 * (x**-13 - x**-7)     # |V'(x)| for 0 < x <= 1

# ------------------------------------------------------------ exact check of one certificate
def check_cert(c, force_m0=False, verbose=True):
    R = Fr(c['R']); m = Fr(0) if force_m0 else Fr(c['m']); cc = Fr(c['c'])
    alpha, beta = Fr(c['alpha']), Fr(c['beta'])
    psi = [Fr(x, c['den']) for x in c['psi']]
    edges = edges_for(R)
    assert len(psi) == len(edges) - 1 and all(w >= 0 for w in psi) and m >= 0
    assert 2 * R * R <= alpha * alpha, 'Blichfeldt needs R sqrt2 <= alpha'
    assert R < alpha < beta < 1, 'interval'
    S_end = edges[-1]; assert S_end >= T0 + R
    # tail: for r >= T0+R, F(r) >= c (8 pi/15) R^3 r^-6 >= (2 + 12 m / T0) r^-6 >= -V(r) + m|V'(r)|
    assert cc * Fr(8, 15) * PI_LO * R**3 >= 2 + 12 * m / T0, 'tail constant'
    # constraint on [alpha, S_end]: r^13 (F - (-V + m|V'|)) >= 2 pi_lo P r^12 + r - 2 r^7 - 12 m sg (1 - r^6)
    # with sg = +1 on r <= 1 and sg = -1 on r >= 1 (pi_lo is valid because P >= 0 there)
    bps = breakpoints(R, edges, alpha, S_end, extra=[Fr(1)])
    depth = 0; npieces = 0
    for p, q in zip(bps[:-1], bps[1:]):
        P = piece_poly(R, edges, psi, p, q)
        sg = 1 if q <= 1 else -1
        rhs = [Fr(0)] * 14
        rhs[1] += 1; rhs[7] += -2
        rhs[0] += -12 * m * sg; rhs[6] += 12 * m * sg
        Q = padd(pscale(pmul(P, [Fr(0)] * 12 + [Fr(1)]), 2 * PI_LO), rhs)
        lb, dep = bern_lower(Q, p, q, need_nonneg=True)
        depth = max(depth, dep); npieces += 1
        if lb < 0:
            if verbose: print('  constraint fails on [%.6f, %.6f]' % (p, q))
            return dict(ok=False, why='constraint', at=float(p))
    int_psi = Fr(4, 3) * PI_HI * (sum(w * (edges[k + 1]**3 - edges[k]**3) for k, w in enumerate(psi)) + cc / T0**3)
    F0 = 4 * PI_LO * sum(w * shell_b0(R, edges[k], edges[k + 1]) for k, w in enumerate(psi))
    Pmin = None
    bp2 = breakpoints(R, edges, alpha, beta)
    for p, q in zip(bp2[:-1], bp2[1:]):
        lb, _ = bern_lower(piece_poly(R, edges, psi, p, q), p, q)
        Pmin = lb if Pmin is None else min(Pmin, lb)
    Fa = 2 * PI_LO * max(Pmin, Fr(0)) / beta          # F(a) >= Fa for all a in [alpha, beta]
    obj = int_psi - F0 - Fa
    left = V(beta) + m * absdV_below1(beta) + 1        # V + m|V'| is decreasing on (0, 1)
    margin = left - obj
    res = dict(ok=margin > 0, alpha=alpha, beta=beta, R=R, m=m, obj=obj, left=left, margin=margin,
               depth=depth, pieces=npieces)
    if verbose:
        print('  [%.6f, %.6f]  R=%s  m=%s  int psi-F0-F(a) <= %.6f   V(b)+m|V\'(b)|+1 = %.6f   margin = %.6f  depth %d  pieces %d'
              % (alpha, beta, c['R'], str(m), obj, left, margin, depth, npieces), flush=True)
    return res

def check_all(fn, force_m0=False):
    certs = json.load(open(fn))['certs']
    prev = None; allok = True
    for c in certs:
        r = check_cert(c, force_m0)
        if prev is not None:
            assert Fr(c['alpha']) <= prev, 'gap between intervals'
        prev = Fr(c['beta'])
        allok &= bool(r['ok'])
    a0 = Fr(certs[0]['alpha'])
    if allok:
        print('PROVED: (H1)+(H2) exclude every a in [%s, %s] = [%.6f, %.6f]' % (a0, prev, a0, prev))
    else:
        print('NOT PROVED: some certificate fails')
    return allok

# ------------------------------------------------------------ floating-point LP construction
def build_lp(R, alpha, beta, eta=2e-4):
    import numpy as np
    from scipy.optimize import linprog
    Rf = float(R)
    edges = edges_for(R); ef = np.array([float(e) for e in edges]); s1, s2 = ef[:-1], ef[1:]
    def Fmat(rs):
        rs = np.asarray(rs, float)[:, None]
        lo = np.maximum(s1[None, :] - rs, -Rf); hi = np.minimum(s2[None, :] - rs, Rf)
        W = lambda u: Rf**4 * u - 2 / 3 * Rf**2 * u**3 + u**5 / 5
        X = lambda u: -(Rf**2 - u * u)**3 / 6
        f = lambda u: rs * W(u) + X(u)
        return 2 * np.pi * np.where(hi > lo, (f(hi) - f(lo)) / (4 * Rf * Rf), 0.0) / rs
    bps = [float(x) for x in breakpoints(R, edges, Fr(alpha), edges[-1], extra=[Fr(1)])]
    rs = np.unique(np.concatenate([np.linspace(p, q, 7) for p, q in zip(bps[:-1], bps[1:])]))
    A = Fmat(rs)
    Vr = rs**-12 - 2 * rs**-6
    dV = np.abs(12 * rs**-13 - 12 * rs**-7)
    ss = np.linspace(float(alpha), float(beta), 8)
    Ks = Fmat(ss)
    vol = 4 * np.pi / 3 * (s2**3 - s1**3)
    hi0 = np.minimum(s2, Rf); g = lambda s: s**3 / 3 - s**5 / (5 * Rf * Rf)
    K0 = 4 * np.pi * np.where(hi0 > s1, g(hi0) - g(np.minimum(s1, hi0)), 0.0)
    n = len(vol)
    # vars psi(n), m, t ; constraint A psi - dV m >= -V + eta|V| + 1e-6 r^-6 ; t <= F(s)
    rhs = -Vr + eta * (np.abs(Vr) + 0.05 * dV) + 1e-5 * rs**-6
    Aub = np.vstack([np.hstack([-A, dV[:, None], np.zeros((len(rs), 1))]),
                     np.hstack([-Ks, np.zeros((len(ss), 1)), np.ones((len(ss), 1))])])
    bub = np.concatenate([-rhs, np.zeros(len(ss))])
    b = float(beta)
    cobj = np.concatenate([vol - K0, [-abs(12 * b**-13 - 12 * b**-7)], [-1.0]])
    res = linprog(cobj, A_ub=Aub, b_ub=bub, bounds=[(0, None)] * n + [(0, 0.2), (None, None)], method='highs')
    assert res.status == 0, res.message
    m = Fr(math.floor(res.x[n] * 10**7), 10**7)
    cc = (2 + 12 * m / T0) * Fr(15, 8) / (PI_LO * R**3) * Fr(1000001, 1000000)
    psi = [int(math.ceil(x * DEN)) if x > 1e-12 else 0 for x in res.x[:n]]
    tail = 4 * np.pi / 3 * float(cc) / float(T0)**3
    est = (b**-12 - 2 * b**-6) + 1 - (res.fun + tail)
    return dict(R=str(R), alpha=str(alpha), beta=str(beta), m=str(m), c=str(cc), den=DEN, psi=psi), est

def run(out, start):
    certs = []
    alpha = Fr(start)
    for it in range(60):
        R = Fr(math.floor(float(alpha) / math.sqrt(2) * 10**6), 10**6)
        while 2 * R * R > alpha * alpha: R -= Fr(1, 10**6)
        lo, hi, best = float(alpha), min(float(alpha) + 0.03, 0.99), None
        for _ in range(16):
            mid = (lo + hi) / 2
            c, est = build_lp(R, alpha, Fr(mid).limit_denominator(10**7))
            if est > 0.08: lo, best = mid, c
            else: hi = mid
        if best is None:
            print('no progress at alpha =', float(alpha)); break
        beta = Fr(math.floor(lo * 10**6), 10**6)
        if beta <= alpha: print('stalled'); break
        c, est = build_lp(R, alpha, beta)
        r = check_cert(c)
        if not r['ok']:
            beta = alpha + (beta - alpha) * Fr(7, 10); beta = Fr(math.floor(beta * 10**6), 10**6)
            c, est = build_lp(R, alpha, beta); r = check_cert(c)
            if not r['ok']: print('exact check failed, stop'); break
        certs.append(c)
        json.dump(dict(certs=certs), open(out, 'w'))
        if beta - alpha < Fr(2, 10**5): break
        alpha = beta
    print('final beta', float(alpha if not certs else Fr(certs[-1]['beta'])))

def controls(fn):
    """Negative controls: each modified certificate must be rejected."""
    certs = json.load(open(fn))['certs']
    last = dict(certs[-1])
    print('control 1: all certificates with m = 0 (no force balance)')
    r1 = any([check_cert(c, force_m0=True)['ok'] for c in certs])
    print('control 2: last certificate with beta raised to 0.7400')
    c = dict(last); c['beta'] = '37/50'; r2 = check_cert(c)
    print('control 3: last certificate with m doubled (tail constant doubled too)')
    c = dict(last); c['m'] = str(2 * Fr(last['m'])); c['c'] = str(2 * Fr(last['c'])); r3 = check_cert(c)
    print('control 4: last certificate with the largest psi weight halved')
    c = dict(last); psi = list(c['psi']); k = psi.index(max(psi)); psi[k] //= 2; c['psi'] = psi; r4 = check_cert(c)
    print('control 5: last certificate with tail constant times 0.99')
    c = dict(last); c['c'] = str(Fr(last['c']) * Fr(99, 100))
    try:
        check_cert(c); r5 = True
    except AssertionError as e:
        print('  rejected:', e); r5 = False
    print('all controls rejected:', not (r1 or r2['ok'] or r3['ok'] or r4['ok'] or r5))

if __name__ == '__main__':
    if sys.argv[1] == 'controls': controls(sys.argv[2])
    if sys.argv[1] == 'run': run(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'check': check_all(sys.argv[2], force_m0='--m0' in sys.argv)
