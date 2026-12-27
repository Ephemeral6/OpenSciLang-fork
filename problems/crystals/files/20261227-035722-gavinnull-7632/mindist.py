#!/usr/bin/env python3
"""Minimal-distance bound for N-point Lennard-Jones minimisers, V(r) = r^-12 - 2 r^-6.

Method (see record): weighted Blichfeldt inequality + radial LP certificate,
checked in exact rational arithmetic (fractions.Fraction, Bernstein polynomials).

  python3 mindist.py run   OUT.json      # build all certificates (needs numpy, scipy)
  python3 mindist.py check OUT.json      # exact check, standard library only
  python3 mindist.py local OUT.json D1 D2 ...   # certificates for L(d) lower bounds
  python3 mindist.py checklocal OUT.json        # exact check of L(d) certificates
"""
import sys, json, math
from fractions import Fraction as Fr

PI_LO = Fr(314159265358979, 10**14)
PI_HI = Fr(314159265358980, 10**14)
H = Fr(1, 50)          # shell width
T0 = Fr(6)             # tail psi = c s^-6 for s >= T0
R_START = Fr(89, 100)  # V(r) >= 0 for r <= 0.89 (0.89^6 < 1/2)
DEN = 2**24

# ---------------------------------------------------------------- polynomials
def padd(p, q):
    n = max(len(p), len(q)); return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]
def pmul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q): out[i + j] += x * y
    return out
def pscale(p, c): return [c * x for x in p]
def pcomp(p, q):            # p(q(r))
    out, pw = [Fr(0)], [Fr(1)]
    for c in p:
        out = padd(out, pscale(pw, c)); pw = pmul(pw, q)
    return out
def peval(p, x):
    v = Fr(0)
    for c in reversed(p): v = v * x + c
    return v

def WX(R):
    R2 = R * R
    W = [Fr(0), R2 * R2, Fr(0), -Fr(2, 3) * R2, Fr(0), Fr(1, 5)]          # int (R^2-u^2)^2 du
    X = pscale(pcomp([Fr(0), Fr(0), Fr(0), Fr(1)], [R2, Fr(0), Fr(-1)]), Fr(-1, 6))  # int u(R^2-u^2)^2 du
    return W, X

def shell_poly(R, s1, s2, p, q):
    """Polynomial P_k(r) on [p,q] (r > R), where
       (1_[s1,s2] * b)(r) = (2 pi / r) P_k(r),  b(t) = (1 - t^2/R^2)_+ ."""
    m = (p + q) / 2
    lo_const = (s1 - m) <= -R
    hi_const = (s2 - m) >= R
    lo_val = -R if lo_const else s1 - m
    hi_val = R if hi_const else s2 - m
    if lo_val >= hi_val: return None
    W, X = WX(R)
    rpoly = [Fr(0), Fr(1)]
    def F_at(U):            # r*W(U) + X(U), U poly in r
        return padd(pmul(rpoly, pcomp(W, U)), pcomp(X, U))
    Uhi = [R] if hi_const else [s2, Fr(-1)]
    Ulo = [-R] if lo_const else [s1, Fr(-1)]
    return pscale(padd(F_at(Uhi), pscale(F_at(Ulo), -1)), 1 / (4 * R * R))

def shell_val(R, s1, s2, r):
    """exact P_k(r) at a point r > R"""
    lo = max(s1 - r, -R); hi = min(s2 - r, R)
    if lo >= hi: return Fr(0)
    W, X = WX(R)
    f = lambda u: r * peval(W, u) + peval(X, u)
    return (f(hi) - f(lo)) / (4 * R * R)

def shell_b0(R, s1, s2):   # int_shell b dy / (4 pi) = int (1 - s^2/R^2)_+ s^2 ds
    hi = min(s2, R)
    if hi <= s1: return Fr(0)
    g = lambda s: s**3 / 3 - s**5 / (5 * R * R)
    return g(hi) - g(s1)

# ---------------------------------------------------------------- Bernstein
def bern_min_lower(poly, p, q, depth=0, maxdepth=12, need_nonneg=False):
    """lower bound of poly on [p,q] via Bernstein coefficients with subdivision.
       If need_nonneg, subdivide until lower bound >= 0 (returns min lower bound found)."""
    a = pcomp(poly, [p, q - p])
    d = len(a) - 1
    b = [sum(Fr(math.comb(j, i), math.comb(d, i)) * a[i] for i in range(j + 1)) for j in range(d + 1)]
    lb = min(b)
    if need_nonneg and lb < 0 and depth < maxdepth:
        mid = (p + q) / 2
        if min(b[0], b[-1]) < 0:   # endpoint value negative: genuine failure
            return lb, depth
        l1, d1 = bern_min_lower(poly, p, mid, depth + 1, maxdepth, True)
        l2, d2 = bern_min_lower(poly, mid, q, depth + 1, maxdepth, True)
        return min(l1, l2), max(d1, d2)
    return lb, depth

def down(x, k=6):           # decimal string <= x (x Fraction or float)
    x = Fr(x); return f'{math.floor(x * 10**k) / 10**k:.{k}f}'
def up(x, k=6):
    x = Fr(x); return f'{math.ceil(x * 10**k) / 10**k:.{k}f}'

# ---------------------------------------------------------------- certificate pieces
def edges_for(R):
    n = int(math.ceil((T0 + R) / H))
    return [H * k for k in range(n + 1)]

def breakpoints(R, edges, lo, hi):
    pts = {lo, hi}
    for s in edges:
        for x in (s - R, s + R):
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

def check_cert(c, verbose=True):
    """returns dict with exact results; raises AssertionError on failure"""
    R = Fr(c['R']); psi = [Fr(x, c['den']) for x in c['psi']]; cc = Fr(c['c'])
    mode = c['mode']
    edges = edges_for(R)
    assert len(psi) == len(edges) - 1
    assert all(x >= 0 for x in psi)
    # tail: c * m_b >= 2, m_b = (8 pi/15) R^3
    assert cc * Fr(8, 15) * PI_LO * R**3 >= 2, 'tail constant'
    S_end = edges[-1]
    assert S_end >= T0 + R
    r_lo = {'main': R_START, 'scaled': Fr(1)}.get(mode) or max(Fr(c.get('d', 0)), R_START)
    assert r_lo > R
    bps = breakpoints(R, edges, r_lo, S_end)
    worst_depth = 0
    for p, q in zip(bps[:-1], bps[1:]):
        P = piece_poly(R, edges, psi, p, q)
        rhs = [0, 0, 0, 0, 0, 0, Fr(-2)] if mode == 'scaled' else [Fr(1), 0, 0, 0, 0, 0, Fr(-2)]
        Q = padd(pscale(pmul(P, [0] * 11 + [Fr(1)]), 2 * PI_LO), rhs)   # 2 pi_lo P r^11 - 2 r^6 (+1)
        lb, dep = bern_min_lower(Q, p, q, need_nonneg=True)
        worst_depth = max(worst_depth, dep)
        assert lb >= 0, ('constraint fails on', float(p), float(q), float(lb))
    # objective
    int_psi = sum(w * (edges[k + 1]**3 - edges[k]**3) for k, w in enumerate(psi)) * Fr(4, 3) * PI_HI \
        + Fr(4, 3) * PI_HI * cc / T0**3
    F0 = 4 * PI_LO * sum(w * shell_b0(R, edges[k], edges[k + 1]) for k, w in enumerate(psi))
    if mode == 'main':
        a_lo, beta = Fr(c['alpha_lo']), Fr(c['beta'])
        assert a_lo > R and 2 * R * R >= a_lo**2          # [a_lo, beta] contains [R sqrt2, beta]
        bp2 = breakpoints(R, edges, a_lo, beta)
        Pmin = None
        for p, q in zip(bp2[:-1], bp2[1:]):
            lb, _ = bern_min_lower(piece_poly(R, edges, psi, p, q), p, q)
            Pmin = lb if Pmin is None else min(Pmin, lb)
        F2 = 2 * PI_LO * max(Pmin, Fr(0)) / beta           # F(s) >= this for s in [a_lo, beta]
        obj = int_psi - F0 - F2
        Vb = beta**-12 - 2 * beta**-6
        margin = Vb + 1 - obj
        res = dict(mode=mode, R=str(R), alpha=down(math.sqrt(2) * R, 6), beta=str(beta),
                   obj_upper=up(obj), V_beta_plus_1=down(Vb + 1), margin=down(margin), depth=worst_depth)
        assert margin > 0, res
    elif mode == 'local':
        d = Fr(c['d'])
        assert 2 * R * R <= d * d
        obj = int_psi - F0
        res = dict(mode=mode, d=str(d), R=str(R), L_lower_str=down(-obj), half_str=down(-obj / 2), depth=worst_depth)
    else:
        F1 = 2 * PI_LO * sum(w * shell_val(R, edges[k], edges[k + 1], Fr(1)) for k, w in enumerate(psi))
        S1 = int_psi - F0 - F1
        assert 2 * R * R <= 1
        res = dict(mode=mode, R=str(R), S1_upper=up(S1), a0_approx=round(float(2 + S1)**(-1.0 / 6), 6),
                   depth=worst_depth, S1=S1)
    if verbose: print({k: v for k, v in res.items() if k != 'S1'}, flush=True)
    return res

def check_all(fn):
    data = json.load(open(fn))
    certs = data['certs']
    sc = check_cert(certs[0])
    S1 = sc['S1']
    # first interval start alpha_1 = R_1 sqrt2 must satisfy alpha_1^6 (2 + S1) < 1
    R1 = Fr(certs[1]['R'])
    assert 8 * R1**6 * (2 + S1) < 1, 'scaled bound does not reach first interval'
    prev_beta = None
    for c in certs[1:]:
        r = check_cert(c)
        R = Fr(c['R'])
        if prev_beta is not None:
            assert 2 * R * R <= prev_beta**2, 'gap between intervals'
        prev_beta = Fr(c['beta'])
    print('PROVED: every N-point minimiser has minimal distance >', str(prev_beta), '=', float(prev_beta))

# ---------------------------------------------------------------- LP construction (floating point)
def build_lp(R, mode, beta=None, eta=1e-4, d=None):
    import numpy as np
    from scipy.optimize import linprog
    Rf = float(R)
    edges = edges_for(R); ef = np.array([float(e) for e in edges])
    s1, s2 = ef[:-1], ef[1:]
    def Pmat(rs):
        rs = np.asarray(rs, float)[:, None]
        lo = np.maximum(s1[None, :] - rs, -Rf); hi = np.minimum(s2[None, :] - rs, Rf)
        W = lambda u: Rf**4 * u - 2 / 3 * Rf**2 * u**3 + u**5 / 5
        X = lambda u: -(Rf**2 - u * u)**3 / 6
        f = lambda u: rs * W(u) + X(u)
        out = (f(hi) - f(lo)) / (4 * Rf * Rf)
        return np.where(hi > lo, out, 0.0)
    r_lo = {'main': R_START, 'scaled': Fr(1)}.get(mode) or max(Fr(d), R_START)
    bps = [float(x) for x in breakpoints(R, edges, r_lo, edges[-1])]
    rs = []
    for p, q in zip(bps[:-1], bps[1:]):
        rs.extend(np.linspace(p, q, 6))
    rs = np.array(rs)
    A = 2 * np.pi * Pmat(rs) / rs[:, None]
    # relative safety margin (an absolute one is expensive at large r)
    rhs = (2 * rs**-6 - (0 if mode == 'scaled' else rs**-12)) * (1 + eta) + 1e-6 * rs**-6
    vol = 4 * np.pi / 3 * (s2**3 - s1**3)
    hi0 = np.minimum(s2, Rf); g = lambda s: s**3 / 3 - s**5 / (5 * Rf * Rf)
    K0 = 4 * np.pi * np.where(hi0 > s1, g(hi0) - g(np.minimum(s1, hi0)), 0.0)
    cc = Fr(15, 4) / (PI_LO * R**3) * Fr(1000001, 1000000)
    tail = 4 * np.pi / 3 * float(cc) / float(T0)**3
    n = len(vol)
    if mode == 'main':
        ss = np.linspace(float(R) * math.sqrt(2) - 1e-6, float(beta), 6)
        Ks = 2 * np.pi * Pmat(ss) / ss[:, None]
        cobj = np.concatenate([vol - K0, [-1.0]])
        Aub = np.vstack([np.hstack([-A, np.zeros((len(rs), 1))]), np.hstack([-Ks, np.ones((len(ss), 1))])])
        bub = np.concatenate([-rhs, np.zeros(len(ss))])
        bounds = [(0, None)] * n + [(None, None)]
    else:
        K1 = 2 * np.pi * Pmat([1.0])[0] if mode == 'scaled' else 0.0
        cobj = vol - K0 - K1
        Aub, bub, bounds = -A, -rhs, [(0, None)] * n
    res = linprog(cobj, A_ub=Aub, b_ub=bub, bounds=bounds, method='highs')
    assert res.status == 0, res.message
    psi = [int(math.ceil(x * DEN)) if x > 1e-12 else 0 for x in res.x[:n]]
    out = dict(mode=mode, R=str(R), psi=psi, den=DEN, c=str(cc))
    if d is not None: out['d'] = str(d)
    return out, res.fun + tail

def run_local(out, ds):
    certs = []
    for d in ds:
        d = Fr(d)
        R = Fr(math.floor(float(d) / math.sqrt(2) * 10**6), 10**6)
        while 2 * R * R > d * d: R -= Fr(1, 10**6)
        c, val = build_lp(R, 'local', d=d)
        check_cert(c); certs.append(c)
        json.dump(dict(certs=certs), open(out, 'w'))

def check_local(fn):
    for c in json.load(open(fn))['certs']:
        r = check_cert(c, verbose=False)
        print('d =', r['d'], ' L(d) >=', r['L_lower_str'], ' L(d)/2 >=', r['half_str'], ' depth', r['depth'])

def run(out):
    import numpy as np
    certs = []
    c, val = build_lp(Fr(7071, 10000), 'scaled')
    r = check_cert(c); certs.append(c)
    a0 = r['a0_approx']
    start = a0
    V = lambda x: x**-12 - 2 * x**-6
    for it in range(40):
        R = Fr(math.floor(start / math.sqrt(2) * 10**6), 10**6)
        alpha_lo = Fr(math.floor(float(R) * math.sqrt(2) * 10**9), 10**9)
        while 2 * R * R < alpha_lo**2: alpha_lo -= Fr(1, 10**9)
        # bisection for beta using float LP
        lo, hi = float(alpha_lo), float(alpha_lo) + 0.05
        best = None
        for _ in range(14):
            mid = (lo + hi) / 2
            cm, val = build_lp(R, 'main', mid)
            if V(mid) + 1 - val > 1e-3: lo, best = mid, (cm, mid)
            else: hi = mid
        if best is None: print('no progress at', float(R)); break
        cm, b = best
        beta = Fr(math.floor(b * 10**6), 10**6)
        cm['alpha_lo'] = str(alpha_lo); cm['beta'] = str(beta)
        try:
            check_cert(cm)
        except AssertionError as e:
            print('exact check failed, shrinking', e, flush=True)
            beta = Fr(math.floor((float(alpha_lo) + 0.7 * (b - float(alpha_lo))) * 10**6), 10**6)
            cm, _ = build_lp(R, 'main', float(beta)); cm['alpha_lo'] = str(alpha_lo); cm['beta'] = str(beta)
            check_cert(cm)
        certs.append(cm)
        json.dump(dict(certs=certs), open(out, 'w'))
        if float(beta) - start < 2e-5: break
        start = float(beta)
    json.dump(dict(certs=certs), open(out, 'w'))
    print('final beta', float(beta))

if __name__ == '__main__':
    if sys.argv[1] == 'run': run(sys.argv[2])
    elif sys.argv[1] == 'check': check_all(sys.argv[2])
    elif sys.argv[1] == 'local': run_local(sys.argv[2], sys.argv[3:])
    elif sys.argv[1] == 'checklocal': check_local(sys.argv[2])
