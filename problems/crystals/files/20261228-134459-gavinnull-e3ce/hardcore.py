"""What the hard core 0.738863 buys for the two-point method (exact / interval arithmetic).

V(r) = r^-12 - 2 r^-6, each pair once.  Written for OpenSciLang (crystals, crystal-bound).

  python hardcore.py basic  FIXED80 NSHELL WC80 WC96 CERT36   # exact: thresholds, slacks, support
  python hardcore.py blich  CERT36 A [--procs P]              # exact: Blichfeldt functional < 1
  python hardcore.py shells CERT36 A RMAX [--procs P]         # exact + Arb: single-shell counts
  python hardcore.py controls CERT36                          # positive and negative controls
  python hardcore.py counts A                                 # neighbour-count table
  python hardcore.py delsarte CERT36                          # obstruction at a = 0.9744

CERT36 is cert-R36.json of record 20261227-031208-gavinnull-13c8; lambda is divided by (1 - eta),
eta = 29999/10^12, as proved in lj-r36-fft-check (F >= eta on [0, inf)).  Everything except the
ring-code sizes in `shells` (python-flint / Arb balls) is exact rational arithmetic.
"""
import json, sys, math
from fractions import Fraction as Q
from math import comb, factorial
from bisect import bisect_left, bisect_right
from multiprocessing import Pool

A_HC = Q(738863, 10 ** 6)          # hard core of record 20261228-125222-gavinnull-d058
ETA = Q(29999, 10 ** 12)


def V(r):
    return r ** -12 - 2 * r ** -6


def need(ok, msg):
    if not ok:
        raise SystemExit('FAILED: ' + msg)


def fmt_up(x, n=12):
    u = -((-x * 10 ** n) // 1)
    return ('-' if u < 0 else '') + '%d.%0*d' % (abs(u) // 10 ** n, n, abs(u) % 10 ** n)


def fmt_dn(x, n=12):
    u = (x * 10 ** n) // 1
    return ('-' if u < 0 else '') + '%d.%0*d' % (abs(u) // 10 ** n, n, abs(u) % 10 ** n)


# ---------------------------------------------------------------- spectral certificates
def h_at(p, u):
    """h(u) = int_0^inf e^-k k^4 p(k) sinc(k u) dk, exact for rational u."""
    y = u * u
    tot = Q(0)
    for j, pj in enumerate(p):
        if pj:
            n = j + 4
            num = sum((-1) ** l * comb(n, 2 * l + 1) * y ** l for l in range((n - 1) // 2 + 1))
            tot += pj * factorial(j + 3) * num / (1 + y) ** n
    return tot


def h0(p):
    return sum(x * factorial(i + 4) for i, x in enumerate(p))


# ---------------------------------------------------------------- dual measure (13c8 R36)
class Dual:
    def __init__(self, fn):
        d = json.load(open(fn))
        self.R = Q(d['R']); self.D = Q(d['D']); self.lam = Q(d['lam']); self.h = Q(d['h'])
        self.sh = sorted(zip([Q(x) for x in d['radii']], [Q(x) for x in d['weights']]))
        ramps = sorted((Q(b) - self.h, Q(b), Q(x)) for b, x in zip(d['ramp_ends'], d['ramp_coef']))
        need(all(x >= 0 for _, _, x in ramps) and all(w >= 0 for _, w in self.sh), 'nonnegative weights')
        need(all(r1[1] <= r2[0] for r1, r2 in zip(ramps, ramps[1:])), 'ramps disjoint')
        need(ramps[-1][1] <= self.R, 'ramps inside R')
        self.ramps = ramps
        self.lo = [r[0] for r in ramps]
        self.lamp = self.lam / (1 - ETA)
        A6, A12 = self.A(6), self.A(12)
        self.A6, self.A12 = A6, A12
        c6 = A12 / A6
        lo, hi = Q(9, 10), Q(11, 10)
        for _ in range(60):
            mid = (lo + hi) / 2
            if mid ** 6 <= c6:
                lo = mid
            else:
                hi = mid
        lo = Q(math.floor(lo * 10 ** 15), 10 ** 15); hi = Q(math.ceil(hi * 10 ** 15), 10 ** 15)
        need(lo ** 6 <= c6 <= hi ** 6, 'c bracket')
        self.clo, self.chi = lo, hi
        # prefix masses of ramps (mass of ramp j = coef * (b^2 - (b-h)^2)/h)
        self.pre = [Q(0)]
        for a0, b0, x in ramps:
            self.pre.append(self.pre[-1] + x * (b0 * b0 - a0 * a0) / self.h)

    def A(self, n):
        s = sum(w * r ** -n for r, w in self.sh)
        s += sum(x * 2 / self.h * ((b - self.h) ** (2 - n) - b ** (2 - n)) / (n - 2) for _, b, x in self.ramps)
        return s + self.D * self.R ** (3 - n) / (n - 3)

    def ceiling(self):
        return -self.lamp * self.A6 ** 2 / (2 * self.A12)

    def mass_upto(self, x, closed=True):
        """nu([0,x]) (closed) or nu([0,x)) plus outer density D/(4 pi) on |y| > R; unscaled radii."""
        tot = sum(w for r, w in self.sh if (r <= x if closed else r < x))
        j = bisect_right(self.lo, x)            # ramps with lo <= x
        if j:
            tot += self.pre[j - 1]
            a0, b0, c0 = self.ramps[j - 1]
            t = min(x, b0)
            tot += c0 * (t * t - a0 * a0) / self.h
        if x > self.R:
            tot += self.D / 3 * (x ** 3 - self.R ** 3)
        return tot


# ---------------------------------------------------------------- basic
def basic(f80, nsh, wc80, wc96, cert):
    a = A_HC
    print('hard core a = %s, V(a) = %s' % (a, fmt_dn(V(a), 6)))
    d = json.load(open(f80)); p = [Q(x) for x in d['p']]; H0 = h0(p)
    L0 = -H0 / 2
    need(L0 >= Q(-9131675567, 10 ** 9), 'lj-fixed-80 bound')
    T = Q(2 * 9131675567, 10 ** 9)
    print('lj-fixed-80: -h(0)/2 = %s  (two-point value L_0 >= -9.131675567)' % fmt_dn(L0))
    # d1: V(d1) = T.  bracket to 1e-6 by exact bisection (V decreasing on (0,1))
    lo, hi = Q(7, 10), Q(8, 10)
    for _ in range(40):
        mid = (lo + hi) / 2
        if V(mid) >= T:
            lo = mid
        else:
            hi = mid
    d1 = Q(math.floor(lo * 10 ** 6), 10 ** 6)
    need(V(d1) >= T, 'd1')
    print('d1 = %s: V(d1) = %s >= 2*9.131675567 = %s; V(d1 + 1e-6) = %s < it'
          % (d1, fmt_dn(V(d1), 9), fmt_dn(T, 9), fmt_dn(V(d1 + Q(1, 10 ** 6)), 9)))
    need(V(d1 + Q(1, 10 ** 6)) < T, 'd1 sharp')
    need(a <= d1, 'a <= d1')
    print('THEOREM 1: for every d <= %s the two-point LP restricted to |x| >= d has the same value as'
          ' the unrestricted one; in particular for d = 0.738863.' % d1)
    rows = []
    rows.append(('lj-fixed-80', H0, Q(0), Q(0)))
    d = json.load(open(nsh)); p = [Q(x) for x in d['p']]
    rows.append(('lj-neighbor-shell', h0(p), sum(Q(r[-1]) for r in d['shells']), Q(15)))
    for nm, fn in [('lj-weighted-centres deg 80', wc80), ('lj-weighted-centres deg 96', wc96)]:
        d = json.load(open(fn)); p = [Q(x) for x in d['p']]
        rows.append((nm, h0(p), sum(Q(L[4]) for L in d['layers']), Q(37, 2)))
    print('slack of each certificate on 0 < r <= a  (>= V(a) - G*sum(lambda) - h(0), since |h| <= h(0)):')
    for nm, H, w, G in rows:
        sl = V(a) - G * w - H
        need(sl > 0, nm)
        print('  %-28s h(0)/2 = %s  G = %-4s sum(lambda) = %s  slack >= %s'
              % (nm, fmt_dn(H / 2, 9), G, fmt_dn(w, 9), fmt_dn(sl, 6)))
    du = Dual(cert)
    smin = min([r for r, w in du.sh if w > 0] + [r0 for r0, _, x in du.ramps if x > 0])
    E = du.ceiling()
    print('R36 dual: c in [%s, %s], lambda\' = lambda/(1-eta) = %s' % (fmt_dn(du.clo, 12), fmt_up(du.chi, 12), fmt_dn(du.lamp, 12)))
    print('  ceiling -lambda\' A6^2/(2 A12) <= %s' % fmt_up(E))
    need(E <= Q(-9124146198961, 10 ** 12), 'ceiling value')
    print('  support of scaled nu starts at c*%s >= %s; outer ball radius c*R >= %s'
          % (smin, fmt_dn(du.clo * smin, 6), fmt_dn(du.clo * du.R, 6)))
    need(du.clo * smin >= Q(97445, 10 ** 5), 'support')
    print('THEOREM 2: the ceiling -9.124146198961 holds for the two-point LP restricted to |x| >= d,'
          ' every d <= 0.97445.')


# ---------------------------------------------------------------- Blichfeldt functional
G = {}


def kfun(u, R2):
    return R2 / 4 - u * u / 2 + u ** 4 / (4 * R2) if u * u < R2 else Q(0)


def Kint(u, R2):
    return R2 * u / 4 - u ** 3 / 6 + u ** 5 / (20 * R2)


def K1int(u, R2):
    return R2 * u * u / 8 - u ** 4 / 8 + u ** 6 / (24 * R2)


def ramp_int(al, be, t0, t1, R, R2, weight_r=False):
    """int_al^be [r if weight_r else 1] * k(dist(r, [t0,t1])) dr, k = 0 beyond R."""
    tot = Q(0)
    lo, hi = max(al, t0 - R), min(be, t0)                     # below: u = t0 - r
    if lo < hi:
        u0, u1 = t0 - hi, t0 - lo
        if weight_r:
            tot += t0 * (Kint(u1, R2) - Kint(u0, R2)) - (K1int(u1, R2) - K1int(u0, R2))
        else:
            tot += Kint(u1, R2) - Kint(u0, R2)
    lo, hi = max(al, t0), min(be, t1)                         # inside: dist 0
    if lo < hi:
        tot += R2 / 4 * ((hi * hi - lo * lo) / 2 if weight_r else (hi - lo))
    lo, hi = max(al, t1), min(be, t1 + R)                     # above: u = r - t1
    if lo < hi:
        u0, u1 = lo - t1, hi - t1
        if weight_r:
            tot += t1 * (Kint(u1, R2) - Kint(u0, R2)) + (K1int(u1, R2) - K1int(u0, R2))
        else:
            tot += Kint(u1, R2) - Kint(u0, R2)
    return tot


def cell_bound(t0, t1):
    du, R, R2 = G['du'], G['R'], G['R2']
    b = max(Q(0), 1 - t0 * t0 / R2)
    acc = Q(0)
    for r, w in du.sh:
        dist = t0 - r if r < t0 else (r - t1 if r > t1 else Q(0))
        if dist < R and w:
            acc += w * kfun(dist, R2) / (2 * t0 * r)
    i0 = bisect_left(du.lo, t0 - R - du.h); i1 = bisect_right(du.lo, t1 + R)
    s = Q(0)
    for a0, b0, x in du.ramps[i0:i1]:
        if x and b0 > t0 - R:
            s += x * ramp_int(a0, b0, t0, t1, R, R2)
    acc += s / (du.h * t0)
    if t1 + R > du.R:
        big = max(du.R, t1 + R)
        acc += du.D / (2 * t0) * ramp_int(du.R, big + 1, t0, t1, R, R2, weight_r=True)
    return b + du.lamp * acc


def check_cell(args):
    t0, t1, depth = args
    stack = [(t0, t1, depth)]
    worst, leaves, maxd = Q(0), 0, depth
    while stack:
        u0, u1, dp = stack.pop()
        v = cell_bound(u0, u1)
        if v < 1:
            worst = max(worst, v); leaves += 1; maxd = max(maxd, dp)
        else:
            if dp >= 30:
                return (False, u0, u1, v, leaves, maxd)
            m = (u0 + u1) / 2
            stack += [(u0, m, dp + 1), (m, u1, dp + 1)]
    return (True, worst, leaves, maxd)


def init_blich(cert, a):
    du = Dual(cert)
    # kernel radius in unscaled coordinates: any R >= a/(sqrt2 * c); b_R increases with R
    R = Q(math.ceil(float(a) / math.sqrt(2) / float(du.clo) * 10 ** 9) + 1, 10 ** 9)
    need(2 * R * R * du.clo ** 2 >= a * a, 'kernel radius')
    G.update(du=du, R=R, R2=R * R)
    return du, R


def blich(cert, a, procs):
    du, R = init_blich(cert, a)
    smin = min([r for r, w in du.sh if w > 0] + [r0 for r0, _, x in du.ramps if x > 0])
    need(du.clo * smin >= a, 'support of nu_c must lie in |x| >= a')
    ta = smin - R
    tb = du.R + R
    far = du.lamp * du.D * 2 / 15 * R ** 3
    need(far < 1, 'far field')
    print('a = %s, kernel radius R = %s (>= a/(sqrt2 c)), t-range [%s, %s]' % (a, R, fmt_dn(ta, 6), fmt_up(tb, 6)))
    print('t < %s: Phi = b(t) <= 1;  t > %s: Phi = lambda\' (2D/15) R^3 <= %s' % (fmt_dn(ta, 6), fmt_up(tb, 6), fmt_up(far, 6)))
    n = 128
    lo = Q(math.floor(ta * n), n)
    cells = []
    x = lo
    while x < tb:
        cells.append((max(x, Q(1, 10 ** 6)), x + Q(1, n), 0)); x += Q(1, n)
    with Pool(procs, initializer=init_blich, initargs=(cert, a)) as pool:
        res = pool.map(check_cell, cells, chunksize=8)
    bad = [r for r in res if not r[0]]
    need(not bad, 'cell not certified: %s' % (bad[:1],))
    worst = max(r[1] for r in res); leaves = sum(r[2] for r in res); md = max(r[3] for r in res)
    print('PROVED: Phi(t) < 1 on all %d cells (%d leaves, max depth %d); largest cell bound %s'
          % (len(cells), leaves, md, fmt_up(worst, 6)))


# ---------------------------------------------------------------- single-shell counts
def ring_count(rho, a):
    """Size of an explicit code on the sphere of radius rho with all chords >= a (Arb-verified)."""
    from flint import arb
    pi = arb.pi()
    x0 = arb(a.numerator) / a.denominator / 2 / (arb(rho.numerator) / rho.denominator)
    if not (x0 < 1):
        return 1
    th = 2 * x0.asin()
    mr = int(math.floor(float((pi / th).mid())))
    while mr >= 1 and not (pi / mr >= th):
        mr -= 1
    if mr < 1:
        return 1
    n = 2                                        # the two poles
    for k in range(1, mr):
        sp = (pi * k / mr).sin()
        x = x0 / sp                              # sin(theta/2)/sin(phi_k)
        if not (x < 1):
            n += 1
            continue
        al = x.asin()
        nk = int(math.floor(float((pi / al).mid())))
        while nk >= 2 and not (pi / nk >= al):
            nk -= 1
        n += max(nk, 1)
    return n


def init_shells(cert, a, rmax):
    du = Dual(cert)
    G.update(du=du, a=a, rmax=rmax)


DELTA = Q(1, 500)


def ring_job(i):
    a = G['a']
    return ring_count(a + i * DELTA, a)


def shell_job(i):
    du, a = G['du'], G['a']
    N = G['N']
    r2 = a + i * DELTA
    top = du.lamp * du.mass_upto((r2 + DELTA) / du.clo)
    worst = (Q(0), None)
    W = 0; K = 0
    while True:
        rk = r2 - K * a
        if rk < a:
            break
        j = math.floor((rk - a) / DELTA)
        W += N[j]
        lo = max(a, r2 - (K + 1) * a)
        mass = top - (du.lamp * du.mass_upto(lo / du.chi, closed=False) if lo > a else 0)
        if mass >= W:
            return (False, r2, K, mass, W)
        if mass / W > worst[0]:
            worst = (mass / W, (float(r2), K, float(mass), W))
        K += 1
    return (True, worst)


def shells(cert, a, rmax, procs):
    du = Dual(cert)
    smin = min([r for r, w in du.sh if w > 0] + [r0 for r0, _, x in du.ramps if x > 0])
    need(du.clo * smin >= a, 'support')
    n = math.floor((rmax - a) / DELTA) + 1
    with Pool(procs, initializer=init_shells, initargs=(cert, a, rmax)) as pool:
        N = pool.map(ring_job, range(n + 1), chunksize=64)
    G['N'] = N
    with Pool(procs, initializer=_init_shells2, initargs=(cert, a, rmax, N)) as pool:
        res = pool.map(shell_job, range(n), chunksize=64)
    bad = [r for r in res if not r[0]]
    if bad:
        print('NOT PROVED: first failing shell r2 = %s, K = %d, mass %s >= witness %d'
              % (float(bad[0][1]), bad[0][2], float(bad[0][3]), bad[0][4]))
        return
    worst = max((r[1] for r in res), key=lambda z: z[0])
    print('ring codes: N(%s) = %d, N(1.6) = %d, N(%s) = %d'
          % (a, N[0], N[math.floor((Q(16, 10) - a) / DELTA)], rmax, N[n - 1]))
    print('PROVED: every shell [r1, r2] with a <= r1 <= r2 <= %s has m-mass < explicit hard-core count;'
          ' largest ratio %.6f at (cell lower end r2, K, upper bound on m([r2-(K+1)a, r2+1/500]), witness)'
          ' = %s' % (rmax, float(worst[0]), worst[1]))


def _init_shells2(cert, a, rmax, N):
    init_shells(cert, a, rmax)
    G['N'] = N


# ---------------------------------------------------------------- neighbour-count table
def sqrt_hi(x, den=10 ** 12):
    s = Q(math.isqrt(x.numerator * den * den // x.denominator) + 1, den)
    need(s * s >= x, 'sqrt')
    return s


def counts(a):
    """Rigorous upper/lower bounds on the number of atoms j with r1 <= |x_j - x_i| <= r2,
    when all distances (including to x_i) are >= a."""
    print('hard core a = %s' % a)
    print('  shell [r1, r2]      cap bound  volume bound  ring-code witness (radius r2)')
    print('  (cap bound: disjoint caps of half the minimal angle; n/a when two atoms may be radially aligned)')
    for r1, r2 in [(a, Q(91, 100)), (a, Q(1017, 1000)), (Q(948, 1000), Q(1017, 1000)),
                   (Q(9744, 10000), Q(9750, 10000)), (Q(135, 100), Q(150, 100)), (a, Q(150, 100))]:
        r1 = max(r1, a)
        C = max((x * x + y * y - a * a) / (2 * x * y) for x in (r1, r2) for y in (r1, r2))
        cap = math.floor(2 / (1 - sqrt_hi((1 + C) / 2))) if C < 1 else 'n/a'
        # disjoint balls of radius a/2 inside {r1 - a/2 <= |y| <= r2 + a/2}
        vol = math.floor(((r2 + a / 2) ** 3 - max(Q(0), r1 - a / 2) ** 3) / (a / 2) ** 3)
        print('  [%.6f, %.6f]  %9s  %12d  %d' % (float(r1), float(r2), cap, vol, ring_count(r2, a)))


# ---------------------------------------------------------------- controls
def controls(cert):
    # 1. Blichfeldt functional with lambda' doubled must exceed 1 somewhere (the outer density alone
    #    gives 2 * 0.88 at a = 0.9744); 2. a pseudo-neighbourhood with 13 + 1 extra atoms at 0.975
    #    must violate a 13-point bound; 3. hard core 0.98 must be rejected (outside the support).
    du, R = init_blich(cert, Q(9744, 10 ** 4))
    far = 2 * du.lamp * du.D * 2 / 15 * R ** 3
    print('control 1: doubled measure, far-field Phi = %s > 1: %s' % (fmt_dn(far, 6), far > 1))
    t = Q(975, 1000); v = cell_bound(t, t + Q(1, 10 ** 6))
    du.lamp *= 3
    v3 = cell_bound(t, t + Q(1, 10 ** 6))
    print('control 2: Phi bound at t = 0.975 is %s; with lambda\' tripled %s (> 1: %s)'
          % (fmt_up(v, 6), fmt_up(v3, 6), v3 > 1))
    du = Dual(cert)
    smin = min([r for r, w in du.sh if w > 0] + [r0 for r0, _, x in du.ramps if x > 0])
    print('control 3: hard core 0.98 inside support? c*rmin = %s >= 0.98: %s'
          % (fmt_up(du.chi * smin, 6), du.chi * smin >= Q(98, 100)))
    n13 = ring_count(Q(975, 1000), Q(91, 100))
    print('control 4: ring code at radius 0.975 with chord 0.91 has %d points (< 13.385: %s)'
          % (n13, n13 < 13.385))
    # 5. positive control of the convolution formulas: Phi(t) by direct quadrature over the angle
    #    (mpmath, independent of the closed forms) against a degenerate cell bound.
    import mpmath as mp
    du, R = init_blich(cert, A_HC)
    F = lambda x: mp.mpf(x.numerator) / x.denominator
    Rf = F(R)

    def kern(t, r):          # (sigma_r * b_R)(t) = 1/2 int_{-1}^{1} (1 - (t^2+r^2-2trx)/R^2)_+ dx
        x0 = (t * t + r * r - Rf ** 2) / (2 * t * r)
        if x0 >= 1:
            return mp.mpf(0)
        return mp.quad(lambda x: 1 - (t * t + r * r - 2 * t * r * x) / Rf ** 2, [max(-1, x0), 1]) / 2
    for t in [Q(54, 100), Q(90, 100), Q(1600, 1000), Q(2370, 1000), Q(35990, 1000)]:
        tf = F(t)
        val = max(0, 1 - tf ** 2 / Rf ** 2)
        acc = sum(F(w) * kern(tf, F(r)) for r, w in du.sh)
        for a0, b0, x in du.ramps:
            if b0 > t - R and a0 < t + R and x:
                acc += F(x) * mp.quad(lambda r: 2 * r / F(du.h) * kern(tf, r), [F(a0), F(b0)])
        if t + R > du.R:
            acc += F(du.D) * mp.quad(lambda r: r * r * kern(tf, r), [F(du.R), tf + Rf])
        val += F(du.lamp) * acc
        cb = cell_bound(t, t + Q(1, 10 ** 9))
        print('control 5: t = %-6s quadrature Phi = %.9f  exact cell bound = %.9f' % (float(t), float(val), float(cb)))


def delsarte_bound(factors):
    """f = prod (t + c)^e; returns (f(1)/f_0, Legendre coefficients), requiring f_0 > 0 and f_k >= 0."""
    mul = lambda p, q: [sum(p[i] * q[k - i] for i in range(len(p)) if 0 <= k - i < len(q))
                        for k in range(len(p) + len(q) - 1)]
    f = [Q(1)]
    for root, e in factors:
        for _ in range(e):
            f = mul(f, [root, Q(1)])
    P = [[Q(1)], [Q(0), Q(1)]]
    while len(P) < len(f):
        k = len(P) - 1
        P.append([((2 * k + 1) * (P[k][i - 1] if i else 0) - k * (P[k - 1][i] if i < len(P[k - 1]) else 0)) / (k + 1)
                  for i in range(k + 2)])
    mom = lambda p: sum(c * Q(2, i + 1) for i, c in enumerate(p) if i % 2 == 0)
    fk = [(2 * k + 1) * mom(mul(f, P[k])) / 2 for k in range(len(f))]
    need(fk[0] > 0 and all(x >= 0 for x in fk[1:]), 'Legendre coefficients')
    return sum(f) / fk[0], fk


def delsarte(cert):
    """Obstruction at a = 0.9744: the shell [0.9744, 0.975] holds <= 13 atoms (Delsarte LP bound with
    f = (t+1)^3 (t+2/5)^2 (t-501/1000), exact Legendre coefficients), while m puts > 13 there.
    Also: at a = 0.738863 the shell [0.948, 1.017] holds <= 28 atoms (f = (t-20/27)(t+5/6)^2 (t^2-1/9)^2)."""
    a, r1, r2 = Q(9744, 10 ** 4), Q(9744, 10 ** 4), Q(975, 1000)
    s = 1 - a * a / (2 * r2 * r2)       # max cosine: (x^2+y^2-a^2)/(2xy) increases in x, y on the box
    need(s <= Q(501, 1000), 'cosine')
    bound, _ = delsarte_bound([(Q(1), 3), (Q(2, 5), 2), (Q(-501, 1000), 1)])
    du = Dual(cert)
    inside = [(r, w) for r, w in du.sh if du.clo * r >= r1 and du.chi * r <= r2]
    mass = du.lamp * sum(w for _, w in inside)
    need(mass > math.floor(bound), 'mass exceeds the count')
    print('a = 0.9744, shell [0.9744, 0.975]: max cosine %s <= 0.501; Legendre coefficients >= 0;'
          ' Delsarte bound %s, so at most %d atoms' % (fmt_up(s, 6), fmt_up(bound, 6), math.floor(bound)))
    print('m-mass of that shell >= lambda\' * (weights of shells at unscaled %s) = %s > %d:'
          ' dual witness invalid for this constraint'
          % (', '.join(str(r) for r, _ in inside), fmt_dn(mass, 9), math.floor(bound)))
    # f <= 0 on [-1, 20/27] since only the factor t - 20/27 can be negative; monotonicity of the cosine
    # on the box needs r2^2 - r1^2 < a^2
    a, r1, r2 = A_HC, Q(948, 1000), Q(1017, 1000)
    need(r2 * r2 - r1 * r1 < a * a, 'monotone')
    s = 1 - a * a / (2 * r2 * r2)
    need(s <= Q(20, 27), 'cosine')
    bound, fk = delsarte_bound([(Q(-20, 27), 1), (Q(5, 6), 2), (Q(-1, 3), 2), (Q(1, 3), 2)])
    print('a = 0.738863, shell [0.948, 1.017]: max cosine %s <= 20/27; Legendre coefficients >= 0'
          ' (ratios f_k/f_0: %s); Delsarte bound %s = %s, so at most %d atoms (cap bound 29)'
          % (fmt_up(s, 10), ', '.join(str(x / fk[0]) for x in fk), bound, fmt_up(bound, 6), math.floor(bound)))


if __name__ == '__main__':
    cmd = sys.argv[1]
    procs = int(sys.argv[sys.argv.index('--procs') + 1]) if '--procs' in sys.argv else 1
    if cmd == 'basic':
        basic(*sys.argv[2:7])
    elif cmd == 'blich':
        blich(sys.argv[2], Q(sys.argv[3]), procs)
    elif cmd == 'shells':
        shells(sys.argv[2], Q(sys.argv[3]), Q(sys.argv[4]), procs)
    elif cmd == 'controls':
        controls(sys.argv[2])
    elif cmd == 'counts':
        counts(Q(sys.argv[2]))
    elif cmd == 'delsarte':
        delsarte(sys.argv[2])
