#!/usr/bin/env python3
"""Independent ball-arithmetic check of the single-defect family of record
20261226-151413-ephemeral6-390f.  Written from scratch; uses python-flint (arb).

Geometry: triangular layers, side a = 24/25, steps (eps_i w, h_i).  Period N
(odd): h_0 = h_1 = b with eps_0 = eps_1 = +, all other h_j = rho*b, eps_j =
(-1)^(j+1).  alt = same heights, alternating signs.  M_{2p} = per-atom sum of
r^{-2p} over unordered pairs.  Separately optimised energy = -M6^2/M12.

Layer sums by 2D Poisson summation (A = cell area):
  sum_{x in P} (|x+s|^2+z^2)^{-p} = pi z^{2-2p}/(A(p-1))
      + (1/A) sum_{g != 0} cos(g.s) (2 pi/Gamma(p)) (|g|/2z)^{p-1} K_{p-1}(|g| z).
The reciprocal sum is taken explicitly for |g| < n0*G1, the rest is bounded
using e^x K(x) decreasing and the disk-packing count #{|g| < R G1} <= (2R+1)^2.

usage: python -I cert.py [checks] [finite] [tight] [limit] [neg] [cover54] [cover5401]
       python -I cert.py chunk B LO HI SIGN     (B, LO, HI integers or fractions p/q; SIGN = 1 or -1)
"""
import sys
import time
from flint import arb, fmpq, ctx

ctx.prec = 192
SIDE = fmpq(24, 25)
a = arb(SIDE)
PI = arb.pi()
SQ3 = arb(3).sqrt()
AREA = SQ3 / 2 * a * a
G1 = 4 * PI / (SQ3 * a)          # shortest reciprocal vector
UNIT = arb(0, 1)                 # the ball [-1, 1]
GAM = {3: arb(2), 6: arb(120)}
EPS_TAIL = arb(10) ** -45        # target size of the reciprocal tail
ZC = 18                          # from this height on only a bound is used


def make_shells(nmax):
    """q = m^2 - mn + n^2 (|g|^2 = G1^2 q) -> [count with g.w = 0 mod 2pi, count otherwise]."""
    d = {}
    for m in range(-2 * nmax, 2 * nmax + 1):
        for n in range(-2 * nmax, 2 * nmax + 1):
            q = m * m - m * n + n * n
            if 0 < q < nmax * nmax:
                d.setdefault(q, [0, 0])[0 if (m + n) % 3 == 0 else 1] += 1
    return sorted((q, c[0], c[1]) for q, c in d.items())


SHELLS = make_shells(40)


def up(x):
    return arb(x.upper())


def tail(p, z, n0):
    """Upper bound (arb) on (1/A) sum_{|g| >= n0 G1} hat_p(g, z), valid for every height >= z.lower()."""
    zl = arb(z.lower())
    c = G1 * zl
    r = (arb(2 * n0 + 5) / (2 * n0 + 3)) ** 2 * (arb(n0 + 2) / (n0 + 1)) ** (p - 1) * (-c).exp()
    assert r.upper() < 1
    t = 2 * PI / GAM[p] * (2 * n0 + 3) ** 2 * ((n0 + 1) * G1 / (2 * zl)) ** (p - 1) * (n0 * c).bessel_k(p - 1)
    return up(t / (1 - r) / AREA)


def hat(p, g, z):
    return 2 * PI / GAM[p] * (g / (2 * z)) ** (p - 1) * (g * z).bessel_k(p - 1)


def hat_m(p, g, z):
    """hat is decreasing in z: enclose a wide ball by the endpoint values."""
    if z.rad() < SMALL:
        return hat(p, g, z)
    return hat(p, g, arb(z.upper())).union(hat(p, g, arb(z.lower())))


def dhat_m(p, g, z):
    """d hat/dz = -(2pi/Gamma(p)) g (g/2z)^{p-1} K_p(gz); its absolute value is decreasing in z."""
    f = lambda x: -2 * PI / GAM[p] * g * (g / (2 * x)) ** (p - 1) * (g * x).bessel_k(p)
    if z.rad() < SMALL:
        return f(z)
    return f(arb(z.upper())).union(f(arb(z.lower())))


SMALL = arb(10) ** -20
_cache = {}


def bess(p, z):
    """(B_same, B_diff, F) = oscillating parts of the same-site and shifted layer sums, F = B_same - B_diff."""
    key = (p, z) if isinstance(z, fmpq) else None
    if key is not None and key in _cache:
        return _cache[key]
    zz = arb(z) if isinstance(z, fmpq) else z
    if zz.lower() >= ZC:
        t = tail(p, zz, 1)
        out = (UNIT * t, UNIT * t, UNIT * (t * 3 / 2))
    else:
        n0 = 2
        while not tail(p, zz, n0) < EPS_TAIL:
            n0 += 1
        assert n0 <= 40
        s0 = sd = f = arb(0)
        for q, cs, cd in SHELLS:
            if q >= n0 * n0:
                break
            hv = hat_m(p, G1 * arb(q).sqrt(), zz)
            s0 += (cs + cd) * hv
            sd += (arb(cs) - arb(cd) / 2) * hv
            f += (arb(cd) * 3 / 2) * hv
        t = tail(p, zz, n0)
        out = (s0 / AREA + UNIT * t, sd / AREA + UNIT * t, f / AREA + UNIT * (t * 3 / 2))
    if key is not None:
        _cache[key] = out
    return out


def smooth(p, z):
    zz = arb(z) if isinstance(z, fmpq) else z
    return PI * zz ** (2 - 2 * p) / (AREA * (p - 1))


def intralayer(p):
    """(1/2) sum over the triangular lattice of |x|^{-2p} = 3 a^{-2p} zeta(p) L(p, chi_-3)."""
    s = arb(p)
    L = arb(3) ** (-p) * (s.zeta(arb(1) / 3) - s.zeta(arb(2) / 3))
    return 3 * a ** (-2 * p) * s.zeta() * L


INTRA = {p: intralayer(p) for p in (3, 6)}


# ---------------------------------------------------------------- generic evaluator
def generic_moments(heights, signs):
    """Per-atom (M6, M12) of a periodic step sequence; window classes from the actual label sums.
    Sum over the period of starts; smooth parts over full periods via Hurwitz zeta."""
    P = len(heights)
    assert len(signs) == P
    H = sum(heights, fmpq(0))
    bmin = min(heights)
    out = {}
    for p in (3, 6):
        m = 2 * p - 2
        tot = arb(0)
        for i in range(P):
            # smooth part, all windows: k = qP + r
            z0 = fmpq(0)
            for r in range(P):
                if r == 0:
                    tot += PI / (AREA * (p - 1)) * arb(H) ** (-m) * arb(m).zeta()
                else:
                    z0 += heights[(i + r - 1) % P]
                    tot += PI / (AREA * (p - 1)) * arb(H) ** (-m) * arb(m).zeta(arb(z0 / H))
            # oscillating part
            z, s, k = fmpq(0), 0, 0
            while True:
                k += 1
                z += heights[(i + k - 1) % P]
                s += signs[(i + k - 1) % P]
                if z >= ZC:
                    t = tail(p, arb(z), 1)
                    tot += UNIT * up(t / (1 - (-G1 * arb(bmin)).exp()))
                    break
                bs, bd, _ = bess(p, z)
                tot += bs if s % 3 == 0 else bd
        out[p] = INTRA[p] + tot / P
    return out[3], out[6]


def family(b, rho, N):
    heights = [b, b] + [rho * b] * (N - 2)
    signs = [1, 1] + [(-1) ** (j + 1) for j in range(2, N)]
    return heights, signs


def generic_delta(b, rho, N):
    h, s = family(b, rho, N)
    o6, o12 = generic_moments(h, s)
    a6, a12 = generic_moments(h + h, [(-1) ** j for j in range(2 * N)])
    return a6, a12, a6 - o6, a12 - o12


# ---------------------------------------------------------------- closed form
def closed_moments(b, rho, N):
    """alt moments X, Y and the differences u, v (alt minus original), single-defect family."""
    h = rho * b
    d = h - b
    H = 2 * b + (N - 2) * h
    res = {}
    for p in (3, 6):
        m = 2 * p - 2
        # smooth part: windows k = qN + r contain 2q + j short steps
        sm = N * arb(H) ** (-m) * arb(m).zeta()
        for r in range(1, N):
            for j, n in ((0, N - r - 1), (1, 2), (2, r - 1)):
                if n:
                    sm += n * arb(H) ** (-m) * arb(m).zeta(arb((r * h - j * d) / H))
        sm *= PI / (AREA * (p - 1))
        # oscillating part, alt class = parity of k
        osc = arb(0)
        k = 0
        while True:
            k += 1
            if k * b >= ZC:
                t = tail(p, arb(k * b), 1)
                osc += UNIT * up(N * t / (1 - (-G1 * b).exp()))
                break
            q, r = divmod(k, N)
            for j, n in ((0, N - r - 1), (1, 2), (2, r - 1)) if r else ((0, N),):
                if n > 0:
                    bs, bd, _ = bess(p, k * h - (2 * q + j) * d)
                    osc += n * (bs if k % 2 == 0 else bd)
        X = INTRA[p] + (sm + osc) / N
        # u: only windows containing both short steps differ (k < N); c = 1 for k/2 of them when k even
        u = arb(0)
        for jj in range(1, (N - 1) // 2 + 1):
            z = 2 * b + (2 * jj - 2) * h
            if z >= ZC:
                t = tail(p, arb(z), 1)
                qq = (-2 * G1 * arb(h)).exp()
                u += UNIT * up(t * 3 / 2 * (jj / (1 - qq) + qq / (1 - qq) ** 2))
                break
            u += jj * bess(p, z)[2]
        # windows of length >= N: |c F| <= 3/2 tail, all start points
        t = tail(p, arb(N * b), 1)
        u = u / N + UNIT * up(t * 3 / 2 / (1 - (-G1 * b).exp()))
        res[p] = (X, u)
    return res[3][0], res[6][0], res[3][1], res[6][1]


def assess(X, Y, u, v):
    y0 = X / Y
    return dict(y0=y0, orig_scale=2 * u - v, C=2 * u * y0 - v * y0 ** 2,
                delta=X ** 2 / Y - (X - u) ** 2 / (Y - v))


def C_inf(b, rho):
    """Limit N*Delta_N = 2 U y - V y^2, y = optimal scale variable of equal-height ABAB (height rho b).
    b, rho: fmpq or arb balls."""
    bb = arb(b) if isinstance(b, fmpq) else b
    rr = arb(rho) if isinstance(rho, fmpq) else rho
    h = bb * rr
    hl = arb(h.lower())
    UV = {}
    for p in (3, 6):
        s, jj = arb(0), 0
        while True:
            jj += 1
            z = 2 * bb + (2 * jj - 2) * h
            if z.lower() >= ZC:
                t = tail(p, z, 1)
                qq = (-2 * G1 * hl).exp()
                s += UNIT * up(t * 3 / 2 * (jj / (1 - qq) + qq / (1 - qq) ** 2))
                break
            s += jj * bess(p, z)[2]
        UV[p] = s
    XY = {}
    for p in (3, 6):
        s = INTRA[p] + PI * h ** (2 - 2 * p) * arb(2 * p - 2).zeta() / (AREA * (p - 1))
        k = 0
        while True:
            k += 1
            z = k * h
            if z.lower() >= ZC:
                s += UNIT * up(tail(p, z, 1) / (1 - (-G1 * hl).exp()))
                break
            bs, bd, _ = bess(p, z)
            s += bs if k % 2 == 0 else bd
        XY[p] = s
    y = XY[3] / XY[6]
    return dict(U=UV[3], V=UV[6], X=XY[3], Y=XY[6], y=y, C=2 * UV[3] * y - UV[6] * y ** 2)


def sgn(x):
    return 1 if x > 0 else (-1 if x < 0 else 0)


def root(b, lo, hi, tol=fmpq(1, 10 ** 7)):
    """Bisection on C_inf(b, .) between rationals with certified opposite signs."""
    slo, shi = sgn(C_inf(b, lo)['C']), sgn(C_inf(b, hi)['C'])
    assert slo * shi == -1, (lo, hi)
    while hi - lo > tol:
        mid = (lo + hi) / 2
        s = sgn(C_inf(b, mid)['C'])
        assert s != 0
        if s == slo:
            lo = mid
        else:
            hi = mid
    return lo, hi, slo


def tail_d(p, z, n0):
    """Upper bound on (1/A) sum_{|g| >= n0 G1} |d hat_p/dz|, |d hat/dz| = (2pi/Gamma(p)) g (g/2z)^{p-1} K_p(gz)."""
    zl = arb(z.lower())
    c = G1 * zl
    r = (arb(2 * n0 + 5) / (2 * n0 + 3)) ** 2 * (arb(n0 + 2) / (n0 + 1)) ** p * (-c).exp()
    assert r.upper() < 1
    t = 2 * PI / GAM[p] * (2 * n0 + 3) ** 2 * ((n0 + 1) * G1) * ((n0 + 1) * G1 / (2 * zl)) ** (p - 1) * (n0 * c).bessel_k(p)
    return up(t / (1 - r) / AREA)


def bess_d(p, z):
    """z-derivatives of (B_same, B_diff, F) for an arb ball z."""
    if z.lower() >= ZC:
        t = tail_d(p, z, 1)
        return UNIT * t, UNIT * t, UNIT * (t * 3 / 2)
    n0 = 2
    while not tail_d(p, z, n0) < EPS_TAIL:
        n0 += 1
    assert n0 <= 40
    s0 = sd = f = arb(0)
    for q, cs, cd in SHELLS:
        if q >= n0 * n0:
            break
        g = G1 * arb(q).sqrt()
        dv = dhat_m(p, g, z)
        s0 += (cs + cd) * dv
        sd += (arb(cs) - arb(cd) / 2) * dv
        f += (arb(cd) * 3 / 2) * dv
    t = tail_d(p, z, n0)
    return s0 / AREA + UNIT * t, sd / AREA + UNIT * t, f / AREA + UNIT * (t * 3 / 2)


def C_inf_d(b, rho):
    """Enclosure of dC_inf/drho over the ball rho (b rational)."""
    bb = arb(b)
    h = bb * rho
    hl = arb(h.lower())
    UV, dUV = {}, {}
    for p in (3, 6):
        s, ds, jj = arb(0), arb(0), 0
        while True:
            jj += 1
            z = 2 * bb + (2 * jj - 2) * h
            if z.lower() >= ZC:
                qq = (-2 * G1 * hl).exp()
                g1 = jj / (1 - qq) + qq / (1 - qq) ** 2
                g2 = jj * jj / (1 - qq) + 2 * jj * qq / (1 - qq) ** 2 + qq * (1 + qq) / (1 - qq) ** 3
                s += UNIT * up(tail(p, z, 1) * 3 / 2 * g1)
                ds += UNIT * up(tail_d(p, z, 1) * 3 / 2 * 2 * bb * g2)
                break
            s += jj * bess(p, z)[2]
            ds += jj * (2 * jj - 2) * bb * bess_d(p, z)[2]
        UV[p], dUV[p] = s, ds
    XY, dXY = {}, {}
    for p in (3, 6):
        sm = PI * h ** (2 - 2 * p) * arb(2 * p - 2).zeta() / (AREA * (p - 1))
        s, ds, k = INTRA[p] + sm, (2 - 2 * p) * sm / rho, 0
        while True:
            k += 1
            z = k * h
            if z.lower() >= ZC:
                q = (-G1 * hl).exp()
                s += UNIT * up(tail(p, z, 1) / (1 - q))
                ds += UNIT * up(tail_d(p, z, 1) * bb * (k / (1 - q) + q / (1 - q) ** 2))
                break
            i = 0 if k % 2 == 0 else 1
            s += bess(p, z)[i]
            ds += k * bb * bess_d(p, z)[i]
        XY[p], dXY[p] = s, ds
    X, Y, dX, dY = XY[3], XY[6], dXY[3], dXY[6]
    y = X / Y
    dy = (dX * Y - X * dY) / Y ** 2
    U, V, dU, dV = UV[3], UV[6], dUV[3], dUV[6]
    return 2 * dU * y + 2 * U * dy - dV * y ** 2 - 2 * V * y * dy


def cover(b, lo, hi, want, minw=fmpq(1, 10 ** 9), stats=None, first_fail=False):
    """Certify sign(C_inf(b, rho)) == want for every rho in [lo, hi]: on each piece the mean-value
    enclosure C(mid) + C'([l, r]) [-w, w] must have the wanted sign; otherwise bisect."""
    stack, bad = [(lo, hi)], []
    while stack:
        l, r = stack.pop()
        m = (l + r) / 2
        cm = C_inf(b, m)['C']
        if stats is not None:
            stats[0] += 1
        if sgn(cm) == -want:
            bad.append((l, r, 'opposite at midpoint'))
            if first_fail:
                return bad
            continue
        c = cm + C_inf_d(b, arb(m) + UNIT * arb((r - l) / 2)) * UNIT * arb((r - l) / 2)
        if sgn(c) == want:
            continue
        if r - l < minw:
            bad.append((l, r, 'undecided'))
            if first_fail:
                return bad
            continue
        stack += [(m, r), (l, m)]
    return bad


def fmt(x, n=12):
    return x.str(n, radius=False) + ' ' + '[%s, %s]' % (x.lower().str(n, radius=False), x.upper().str(n, radius=False))


def section_checks():
    print('== checks')
    print('A =', fmt(AREA), ' G1 =', fmt(G1), ' shells(q<1600) =', len(SHELLS))
    # direct real-space sums (floating point, radius R, crude tail) against the Poisson form
    import math
    af = 0.96
    for p, z, R in ((3, 0.5401, 400.0), (6, 0.5401, 60.0), (3, 0.75614, 400.0)):
        for shift in (0, 1):
            s = 0.0
            M = int(R / af * 1.2) + 2
            for i in range(-M, M + 1):
                for j in range(-M, M + 1):
                    x = af * (i + j / 2 + shift * 0.5)
                    y = af * (j * math.sqrt(3) / 2 + shift * math.sqrt(3) / 6)
                    r2 = x * x + y * y
                    if r2 <= R * R:
                        s += (r2 + z * z) ** -p
            Af = math.sqrt(3) / 2 * af * af
            s += math.pi / Af * (R * R + z * z) ** (1 - p) / (p - 1)   # continuum tail
            zq = fmpq(5401, 10000) if z == 0.5401 else fmpq(75614, 100000)
            exact = smooth(p, zq) + bess(p, zq)[shift]
            print('p=%d z=%.5f %s direct %.13e  poisson %s' % (p, z, 'same' if shift == 0 else 'diff', s, fmt(exact, 14)))
    for p, R in ((3, 600.0), (6, 60.0)):
        s = 0.0
        M = int(R / 0.96 * 1.2) + 2
        for i in range(-M, M + 1):
            for j in range(-M, M + 1):
                if i == 0 and j == 0:
                    continue
                r2 = 0.96 ** 2 * (i * i + i * j + j * j)
                if r2 <= R * R:
                    s += r2 ** -p
        s += math.pi / (math.sqrt(3) / 2 * 0.96 ** 2) * R ** (2 - 2 * p) / (p - 1)
        print('intralayer p=%d direct/2 %.13e  closed %s' % (p, s / 2, fmt(INTRA[p], 14)))
    # brute-force window counting against the closed-form weights
    for N in (5, 7, 9, 11, 21):
        h, s = family(fmpq(1), fmpq(2), N)
        cnt, cw = {}, {}
        for i in range(N):
            for k in range(1, N):
                js = sum(1 for t in range(k) if (i + t) % N in (0, 1))
                cnt[(k, js)] = cnt.get((k, js), 0) + 1
                so = sum(s[(i + t) % N] for t in range(k))
                c = (1 if k % 2 == 0 else 0) - (1 if so % 3 == 0 else 0)
                if c:
                    cw[(k, js)] = cw.get((k, js), 0) + c
        okc = all(cnt.get((k, j), 0) == n for k in range(1, N) for j, n in ((0, N - k - 1), (1, 2), (2, k - 1)))
        okw = cw == {(k, 2): k // 2 for k in range(2, N, 2)}
        print('N=%d window counts match closed form: %s; nonzero c only at k even, two short steps, weight k/2: %s' % (N, okc, okw))
    # generic (actual labels, all window lengths) against closed form
    for N, b, rho in ((5, fmpq(5401, 10000), fmpq(7, 5)), (7, fmpq(5401, 10000), fmpq(7, 5)), (9, fmpq(5619, 10000), fmpq(9600, 5619))):
        g = generic_delta(b, rho, N)
        c = closed_moments(b, rho, N)
        ag, ac = assess(*g), assess(*c)
        print('N=%d b=%s rho=%s  generic delta %s' % (N, b, rho, fmt(ag['delta'], 14)))
        print('            closed  delta %s  overlap %s' % (fmt(ac['delta'], 14), ag['delta'].overlaps(ac['delta'])))
        print('            generic alt (M6, M12) %s %s' % (fmt(g[0], 14), fmt(g[1], 14)))
        print('            generic orig (M6, M12) %s %s' % (fmt(g[0] - g[2], 14), fmt(g[1] - g[3], 14)))


def section_finite():
    print('== finite N, closed form')
    cases = [(fmpq(5619, 10000), fmpq(9600, 5619), 1001), (fmpq(5401, 10000), fmpq(29, 20), 1001),
             (fmpq(5401, 10000), fmpq(71, 50), 1001), (fmpq(5401, 10000), fmpq(71, 50), 4001),
             (fmpq(5401, 10000), fmpq(7, 5), 4001), (fmpq(5401, 10000), fmpq(7, 5), 16001)]
    for b, rho, N in cases:
        t = time.time()
        X, Y, u, v = closed_moments(b, rho, N)
        r = assess(X, Y, u, v)
        print('b=%s rho=%s N=%d  min h/a=%s  (%.0fs)' % (b, rho, N, b / SIDE, time.time() - t))
        print('   X=%s Y=%s y0=%s' % (fmt(X, 10), fmt(Y, 10), fmt(r['y0'], 8)))
        print('   N*u=%s N*v=%s' % (fmt(u * N, 10), fmt(v * N, 10)))
        print('   orig_scale=%s' % fmt(r['orig_scale'], 10))
        print('   C=%s' % fmt(r['C'], 10))
        print('   DELTA=%s  N*DELTA=%s  sign %d' % (fmt(r['delta'], 10), fmt(r['delta'] * N, 6), sgn(r['delta'])))


def section_tight():
    fast()
    print('== finite N at b = 0.54 = 9a/16, ratios below 1.40')
    for b, rho, N in ((fmpq(27, 50), fmpq(1396, 1000), 4001), (fmpq(27, 50), fmpq(1396, 1000), 16001),
                      (fmpq(27, 50), fmpq(13955, 10000), 16001), (fmpq(27, 50), fmpq(13955, 10000), 64001)):
        t = time.time()
        r = assess(*closed_moments(b, rho, N))
        print('b=%s rho=%s N=%d min h/a=%s DELTA=%s N*DELTA=%s sign %+d (%.0fs)' % (b, rho, N, b / SIDE, fmt(r['delta'], 8),
              fmt(r['delta'] * N, 5), sgn(r['delta']), time.time() - t))
        sys.stdout.flush()


def section_limit():
    print('== limit C_inf')
    for b, rho in ((fmpq(5619, 10000), fmpq(9600, 5619)), (fmpq(27, 50), fmpq(1)), (fmpq(5401, 10000), fmpq(71, 50)),
                   (fmpq(5401, 10000), fmpq(7, 5))):
        r = C_inf(b, rho)
        print('b=%s rho=%s U=%s V=%s y=%s C=%s' % (b, rho, fmt(r['U'], 9), fmt(r['V'], 9), fmt(r['y'], 9), fmt(r['C'], 6)))
    for b, lo, hi in ((fmpq(27, 50), fmpq(139, 100), fmpq(140, 100)), (fmpq(5401, 10000), fmpq(139, 100), fmpq(140, 100)),
                      (fmpq(109, 200), fmpq(14, 10), fmpq(141, 100)), (fmpq(5619, 10000), fmpq(145, 100), fmpq(146, 100)),
                      (fmpq(5619, 10000), fmpq(217, 100), fmpq(218, 100)), (fmpq(23, 40), fmpq(156, 100), fmpq(157, 100)),
                      (fmpq(23, 40), fmpq(178, 100), fmpq(179, 100))):
        l, h, s = root(b, lo, hi)
        print('b=%s: C_inf changes sign in [%s, %s] = [%.7f, %.7f], sign %+d -> %+d' % (b, l, h, float(l), float(h), s, -s))


def fast():
    """Cheaper but still rigorous settings (tails are bounded either way)."""
    global EPS_TAIL, ZC
    EPS_TAIL, ZC = arb(10) ** -30, 10
    ctx.prec = 128


def run_cover(jobs):
    fast()
    print('== cover: every rho in an interval, mean-value enclosure; tail target 1e-30, prec', ctx.prec)
    b, r0, e = fmpq(27, 50), fmpq(7, 5), fmpq(1, 10 ** 6)
    fd = (C_inf(b, r0 + e)['C'] - C_inf(b, r0 - e)['C']) / (2 * arb(e))
    print('derivative check b=0.54 rho=1.4: analytic %s  central difference %s' % (fmt(C_inf_d(b, arb(r0)), 9), fmt(fd, 9)))
    for b, lo, hi, want in jobs:
        st = [0]
        t = time.time()
        bad = cover(b, lo, hi, want, stats=st)
        print('b=%s rho in [%s, %s] = [%.7f, %.7f] sign %+d: %s  (%d pieces, %.0fs)' % (b, lo, hi, float(lo), float(hi), want,
              'CERTIFIED' if not bad else 'FAILED %s' % [(float(x), float(y), w) for x, y, w in bad[:3]], st[0], time.time() - t))
        sys.stdout.flush()


def section_cover54():
    b = fmpq(27, 50)
    run_cover([(b, fmpq(1), fmpq(1395032, 10 ** 6), 1), (b, fmpq(1395034, 10 ** 6), fmpq(5, 2), -1)])


def section_cover5401():
    b = fmpq(5401, 10000)
    run_cover([(b, fmpq(1), fmpq(1395213, 10 ** 6), 1), (b, fmpq(1395216, 10 ** 6), fmpq(5, 2), -1)])

def section_neg():
    fast()
    print('== negative controls')
    b = fmpq(5401, 10000)
    for rho, N in ((fmpq(139, 100), 4001), (fmpq(7, 5), 1001)):
        r = assess(*closed_moments(b, rho, N))
        print('b=%s rho=%s N=%d DELTA=%s sign %+d' % (b, rho, N, fmt(r['delta'], 8), sgn(r['delta'])))
    # perturbed sign claims must fail
    for lo, hi, want in ((fmpq(1395, 1000), fmpq(5, 2), -1), (fmpq(1), fmpq(13951, 10000), 1)):
        bad = cover(fmpq(27, 50), lo, hi, want, first_fail=True)
        print('claim b=0.54 sign %+d on [%s, %s]: %s' % (want, float(lo), float(hi),
              'certified (unexpected)' if not bad else 'fails, first bad %s' % ((float(bad[0][0]), float(bad[0][1]), bad[0][2]),)))
    # wrong counting rule (every one of the k-1 windows with both short steps gets c = 1 for even k)
    h = b * fmpq(7, 5)
    Uw = sum(((k - 1) * bess(3, 2 * b + (k - 2) * h)[2] for k in range(2, 40, 2)), arb(0))
    Ur = C_inf(b, fmpq(7, 5))['U']
    print('U with k-1 weights %s vs k/2 weights %s overlap %s' % (fmt(Uw, 8), fmt(Ur, 8), Uw.overlaps(Ur)))


if __name__ == '__main__':
    print('python-flint arb, prec', ctx.prec, 'bits; a =', SIDE)
    if sys.argv[1:2] == ['chunk']:
        # python -I cert.py chunk B LO HI SIGN : certify sign(C_inf(B, rho)) = SIGN for all rho in [LO, HI]
        fast()
        b, lo, hi = (fmpq(*map(int, s.split('/'))) if '/' in s else fmpq(int(s)) for s in sys.argv[2:5])
        want = int(sys.argv[5])
        st, t = [0], time.time()
        bad = cover(b, lo, hi, want, stats=st)
        print('chunk b=%s rho in [%s, %s] = [%.7f, %.7f] sign %+d: %s  (%d pieces, %.0fs)' % (b, lo, hi, float(lo), float(hi), want,
              'CERTIFIED' if not bad else 'FAILED %s' % [(float(x), float(y), w) for x, y, w in bad[:3]], st[0], time.time() - t))
        sys.exit(0)
    want = sys.argv[1:] or ['checks', 'finite', 'tight', 'limit', 'neg']
    for w in want:
        t = time.time()
        globals()['section_' + w]()
        print('-- %s done in %.0fs' % (w, time.time() - t))
        sys.stdout.flush()
