"""Rigorous check of a radial dual measure for the two-point LP bound of V(r) = r^-12 - 2 r^-6 in R^3.

nu = sum_i w_i sigma_{r_i} + sum_j a_j rho_j,  rho_j = radial density 2r/h on [b_j - h, b_j]
(sigma_r: uniform probability measure on the sphere of radius r).
mu = delta_0 + lam * [ nu - (D/4pi) 1_{|x|<R} dx ],  F(k) = mu^(k) = 1 + lam*G(k),
G(k) = sum_i w_i sinc(k r_i) + sum_j a_j 2(cos k(b_j-h) - cos k b_j)/(h k^2) - D (sin kR - kR cos kR)/k^3.
If F >= 0 on [0, inf), every continuous positive definite H with H(x) <= V(|x|) for x != 0 satisfies
-H(0)/2 <= -lam*A6^2/(2*A12),  A_n = int r^-n dnu + D R^(3-n)/(n-3).

Input JSON: exact fractions as strings for R, D, lam, radii, weights and (optional) h, ramp_ends, ramp_coef.
Checks (exact rationals or Arb balls at 128 bits):
  * |G''| <= M = 2 int_0^R u^2 |g(u)| du, g = 1-D projection of nu - (D/4pi)1_{|x|<R} (exact; g is
    convex quadratic between breakpoints, so max|g| on a segment is at an end or at the vertex);
  * [0, k0]: G(k) >= G(0) - M k^2/2 (G is even);
  * [k0, K]: cells [m-h, m+h], G >= G(m) - |G'(m)| h - M h^2/2, bisect on failure;
  * [K, inf): |G| <= sum w_i/(r_i k) + 4 sum a_j/(h k^2) + D(1+kR)/k^3, decreasing in k (exact).
usage: python verify_dual.py cert.json [lam_num lam_den] [--procs P] [--wscale p/q]
"""
import json, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool
import flint
from flint import arb, fmpq

PREC = 128

def load(path, lam=None, wscale=Fr(1)):
    d = json.load(open(path))
    h = None; b = []; a = []
    if 'common_denominator' in d:  # format of the 7813 attachment dual-R6.json
        q = d['common_denominator']
        R = Fr(d['R']); D = Fr(d['D_numerator'], q)
        r = [Fr(x, q) for x in d['shell_radius_numerators']]
        w = [Fr(x, q) * wscale for x in d['shell_weight_numerators']]
        if lam is None: lam = Fr(1)
    else:
        R = Fr(d['R']); D = Fr(d['D'])
        r = [Fr(x) for x in d['radii']]; w = [Fr(x) * wscale for x in d['weights']]
        if d.get('ramp_ends'):
            h = Fr(d['h']); b = [Fr(x) for x in d['ramp_ends']]; a = [Fr(x) * wscale for x in d['ramp_coef']]
        if lam is None: lam = Fr(d['lam'])
    assert R > 0 and D >= 0 and lam > 0
    assert all(0 < x <= R for x in r) and all(x >= 0 for x in w) and len(r) == len(w)
    if b:
        assert h > 0 and all(h < x <= R for x in b) and all(x >= 0 for x in a) and len(a) == len(b)
    return R, D, r, w, h, b, a, lam

def curvature(R, D, r, w, h, b, a):
    """M >= 2 int_0^R u^2 |g(u)| du >= sup_k |G''(k)|.
    g(u) = sum_{r_i>=u} w_i/(2 r_i) + sum_j a_j clamp((b_j-u)/h, 0, 1) - D (R^2-u^2)/4 on [0, R]."""
    pts = sorted(set([Fr(0), R] + r + b + [x - h for x in b]))
    # sweep: alpha + beta u + (D/4) u^2 on each segment (s, t)
    M = Fr(0)
    for s, t in zip(pts[:-1], pts[1:]):
        al = -D * R * R / 4; be = Fr(0)
        al += sum(wi / (2 * ri) for ri, wi in zip(r, w) if ri >= t)
        for bj, aj in zip(b, a):
            if t <= bj - h: al += aj
            elif t <= bj: al += aj * bj / h; be -= aj / h
        g = lambda u: al + be * u + D * u * u / 4
        cand = [abs(g(s)), abs(g(t))]
        if D > 0:
            u0 = -2 * be / D
            if s < u0 < t: cand.append(abs(g(u0)))
        M += 2 * max(cand) * (t ** 3 - s ** 3) / 3
    return M

def A(n, R, D, r, w, h, b, a):
    s = sum(wi * ri ** -n for ri, wi in zip(r, w)) + D * R ** (3 - n) / (n - 3)
    s += sum(aj / h * 2 * (bj ** (2 - n) - (bj - h) ** (2 - n)) / (2 - n) for bj, aj in zip(b, a))
    return s

def to_arb(q): return arb(fmpq(q.numerator, q.denominator))

_S = {}
def _init(R, D, r, w, h, b, a, lam, M):
    flint.ctx.prec = PREC
    _S.update(R=to_arb(R), D=to_arb(D), r=[to_arb(x) for x in r], w=[to_arb(x) for x in w],
              h=to_arb(h) if h else None, b=[to_arb(x) for x in b], a=[to_arb(x) for x in a],
              lam=to_arb(lam), M=to_arb(M))

def GdG(m):
    """Arb enclosures of G(m) and G'(m) for an Arb m > 0."""
    g = arb(0); dg = arb(0)
    for ri, wi in zip(_S['r'], _S['w']):
        x = m * ri; s = x.sin(); c = x.cos()
        g += wi * s / x
        dg += wi * (x * c - s) / (x * m)
    if _S['b']:
        h = _S['h']; m2 = m * m
        for bj, aj in zip(_S['b'], _S['a']):
            lo = bj - h
            c1 = (m * lo).cos(); c2 = (m * bj).cos(); s1 = (m * lo).sin(); s2 = (m * bj).sin()
            g += aj * 2 * (c1 - c2) / (h * m2)
            dg += aj * (2 * (bj * s2 - lo * s1) / (h * m2) - 4 * (c1 - c2) / (h * m2 * m))
    R, D = _S['R'], _S['D']
    x = m * R; s = x.sin(); c = x.cos()
    g -= D * (s - x * c) / m ** 3
    dg -= D * (R * R * s / m ** 2 - 3 * (s - x * c) / m ** 4)
    return g, dg

def cell_ok(lo, hi):
    """lo, hi Fractions. True if F > 0 certainly on [lo, hi]; also returns the lower bound used."""
    m = to_arb((lo + hi) / 2); h = to_arb((hi - lo) / 2)
    g, dg = GdG(m)
    low = 1 + _S['lam'] * (g - abs(dg) * h - _S['M'] * h * h / 2)
    return low > 0, low

def run_chunk(args):
    lo, hi, w0, maxdepth = args
    stack = []; x = lo
    while x < hi:
        y = min(x + w0, hi); stack.append((x, y, 0)); x = y
    stack.reverse()
    cells = 0; depth = 0; minlow = None; fail = None
    while stack:
        x, y, dep = stack.pop()
        ok, low = cell_ok(x, y)
        if ok:
            cells += 1; depth = max(depth, dep)
            v = float(low.lower())
            if minlow is None or v < minlow[0]: minlow = (v, float((x + y) / 2))
        elif dep >= maxdepth:
            fail = (float(x), float(y), str(low)); break
        else:
            z = (x + y) / 2; stack.append((z, y, dep + 1)); stack.append((x, z, dep + 1))
    return cells, depth, minlow, fail

def up(q):  # decimal string of q rounded toward +inf at 12 places
    n = -((-q * 10 ** 12).__floor__())
    sg = '-' if n < 0 else ''; n = abs(n)
    return f'{sg}{n // 10**12}.{n % 10**12:012d}'

def main():
    args = sys.argv[1:]
    procs = 16; wscale = Fr(1); lam = None
    if '--procs' in args:
        i = args.index('--procs'); procs = int(args[i + 1]); del args[i:i + 2]
    if '--wscale' in args:
        i = args.index('--wscale'); wscale = Fr(args[i + 1]); del args[i:i + 2]
    path = args[0]
    if len(args) >= 3: lam = Fr(int(args[1]), int(args[2]))
    t0 = time.time()
    R, D, r, w, h, b, a, lam = load(path, lam, wscale)
    M = curvature(R, D, r, w, h, b, a)
    G0 = sum(w) - D * R ** 3 / 3 + sum(aj * (bj ** 2 - (bj - h) ** 2) / h for bj, aj in zip(b, a))
    F0 = 1 + lam * G0
    print(f'shells {len(r)}  ramps {len(b)}  h {h}  R {R}  D {float(D):.9f}  lam {lam} = {float(lam):.12f}')
    print(f'G(0) = {float(G0):.12f}  F(0) = {float(F0):.6e}')
    print(f'|G\'\'| <= M = {float(M):.6f} (projection bound)')
    if F0 <= 0:
        print('NOT VALID: F(0) <= 0'); return 1
    k0 = Fr(1, 2 ** 20)
    while 1 + lam * (G0 - M * k0 ** 2 / 2) <= 0: k0 /= 2
    S1 = sum(wi / ri for ri, wi in zip(r, w)); S2 = 4 * sum(a) / h if b else Fr(0)
    tail = lambda k: 1 - lam * (S1 / k + S2 / k ** 2 + D * (1 + k * R) / k ** 3)
    K = 1
    while tail(Fr(K)) <= 0: K *= 2
    lo, hi = K // 2, K
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if tail(Fr(mid)) > 0: hi = mid
        else: lo = mid
    K = max(hi, 1)
    print(f'[0, 2^-{k0.denominator.bit_length()-1}] by Taylor at 0;  tail: F >= {float(tail(Fr(K))):.6f} for all k >= {K}')
    nch = max(procs * 8, 1)
    edges = [k0 + (Fr(K) - k0) * i / nch for i in range(nch + 1)]
    jobs = [(edges[i], edges[i + 1], Fr(1, 64), 30) for i in range(nch)]
    with Pool(procs, initializer=_init, initargs=(R, D, r, w, h, b, a, lam, M)) as pool:
        res = pool.map(run_chunk, jobs, chunksize=1)
    cells = sum(x[0] for x in res); depth = max(x[1] for x in res)
    fails = [x[3] for x in res if x[3] is not None]
    mins = [x[2] for x in res if x[2] is not None]
    A6, A12 = A(6, R, D, r, w, h, b, a), A(12, R, D, r, w, h, b, a)
    E0 = lam * (A12 - 2 * A6) / 2
    Ec = -lam * A6 * A6 / (2 * A12)
    if fails:
        print('NOT VALID: F > 0 not proved on cell', fails[0])
        print(f'(would-be bound {float(Ec):.12f})')
        return 1
    mn = min(mins)
    print(f'F > 0 on [k0, {K}] with {cells} cells, max depth {depth}; smallest cell lower bound {mn[0]:.3e} near k = {mn[1]:.6f}')
    print(f'A6 = {float(A6):.15f}  A12 = {float(A12):.15f}  c^6 = A12/A6 = {float(A12/A6):.12f}')
    print(f'VALID: L <= {up(E0)} (radii unchanged)')
    print(f'VALID: L <= {up(Ec)} (radii scaled by c)')
    print(f'time {time.time()-t0:.1f}s')
    return 0

if __name__ == '__main__':
    sys.exit(main())
