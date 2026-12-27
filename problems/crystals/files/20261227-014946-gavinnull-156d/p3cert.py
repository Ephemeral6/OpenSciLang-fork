"""Certified neighbourhoods of 9R and FCC among periodic arrangements with 3 atoms per cell.

V(r) = r^-12 - 2 r^-6, each pair once, energy per atom.  phi(q) = q^-6 - 2 q^-3 with q = r^2.

Reference Y0: lattice basis rows B, atoms x_0, x_1, x_2 (Cartesian, all on the grid 2^-30 so that every
bond vector X = x_j - x_i + k B with |X| <= R is an exact double).  Deformation:
    lattice (I+S) B,  atoms (I+S) x_i + u_i,  u_0 = 0, u_1 = d1, u_2 = d2,  S symmetric,
    delta = (s11, s22, s33, s12, s13, s23, d1, d2) in R^12,  |delta|_W^2 = |S|_F^2 + |d1|^2 + |d2|^2.
Region R(sig, tau): ||S||_op <= sig and |u_i - u_j| <= tau for all i, j.  Every orthogonal image and
translate of such an arrangement has the same energy, so this covers all of them.

For a bond X with w = S X + u_j - u_i one has |w| <= eps_X |X|, eps_X = sig + tau/|X| (sig for i = j).
With Delta = 2 X.w + |w|^2 and D(Delta) = 2 [phi(q0+Delta) - phi(q0) - phi'(q0) Delta] / Delta^2 >= kap:
    phi(q) - phi(q0) >= phi'(q0) 2 X.w + phi'(q0) |w|^2 + kap/2 Delta^2,
    kap >= 0:  Delta^2 >= 4(1-eta)(X.w)^2 - (1/eta - 1) eps^2 |X|^2 |w|^2,
    kap <  0:  Delta^2 <= 4(1+eta)(X.w)^2 + (1 + 1/eta) eps^2 |X|^2 |w|^2.
Summing:  E(delta) - E(0) >= g.delta + delta^T A delta  on R(sig, tau).
All sums are done in vectorised interval arithmetic (every float result widened by one ulp with
nextafter, sums by math.fsum then widened), tails beyond the cut-off by a Voronoi-cell integral bound,
and the final steps in exact rational arithmetic.

Usage:  python p3cert.py relax          (floating point: relaxed 9R and HCP parameters)
        python p3cert.py cert [list of sig,tau]
"""
import math, sys, itertools, time
from fractions import Fraction as F
import numpy as np

PI_UP, PI_LO = F(355, 113), F(333, 106)
GRID = 2.0 ** 30
S3 = math.sqrt(3.0)

# ---------------------------------------------------------------- interval arithmetic on numpy arrays
nd = lambda x: np.nextafter(x, -np.inf)
nu = lambda x: np.nextafter(x, np.inf)

class I:
    __slots__ = ("lo", "hi")
    def __init__(s, lo, hi=None):
        s.lo = np.asarray(lo, float); s.hi = s.lo if hi is None else np.asarray(hi, float)
    def __add__(a, b):
        b = b if isinstance(b, I) else I(b)
        return I(nd(a.lo + b.lo), nu(a.hi + b.hi))
    __radd__ = __add__
    def __sub__(a, b):
        b = b if isinstance(b, I) else I(b)
        return I(nd(a.lo - b.hi), nu(a.hi - b.lo))
    def __rsub__(a, b):
        return I(b) - a
    def __mul__(a, b):
        b = b if isinstance(b, I) else I(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return I(nd(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))),
                 nu(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))))
    __rmul__ = __mul__
    def recip(a):  # a > 0
        assert np.all(a.lo > 0)
        return I(nd(1.0 / a.hi), nu(1.0 / a.lo))
    def __truediv__(a, b):
        b = b if isinstance(b, I) else I(b)
        return a * b.recip()
    def sqrt(a):
        assert np.all(a.lo >= 0)
        return I(nd(np.sqrt(a.lo)), nu(np.sqrt(a.hi)))
    def pw(a, n):  # positive interval, integer n >= 1
        r = a
        for _ in range(n - 1):
            r = r * a
        return r
    def sum(a):
        """exact rational enclosure of the sum (fsum is correctly rounded; widen once more)."""
        return (F(float(nd(math.fsum(a.lo.tolist())))), F(float(nu(math.fsum(a.hi.tolist())))))

def phi(q):      # q^-6 - 2 q^-3
    t = q.recip().pw(3)
    return t * t - 2.0 * t
def dphi(q):     # 6 q^-4 - 6 q^-7
    r = q.recip(); t = r.pw(3)
    return 6.0 * (r * t) - 6.0 * (r * t * t)
def ddphi(q):    # 42 q^-8 - 24 q^-5
    r = q.recip(); t = r.pw(4)
    return 42.0 * (t * t) - 24.0 * (t * r)
PHI2_MIN = -1.62   # global minimum of phi'' is -25.2 * 2.8^(-8/3) = -1.61800... (at q^3 = 2.8)

# ---------------------------------------------------------------- exact helpers
def fr(x):
    return F(float(x))

def sqrt_up(x):  # rational upper bound of sqrt(x), x Fraction >= 0
    s = F(math.sqrt(float(x)) * (1 + 1e-15) + 1e-300)
    while s * s < x:
        s *= F(1000000001, 1000000000)
    return s

def sqrt_lo(x):
    if x <= 0:
        return F(0)
    s = F(math.sqrt(float(x)) * (1 - 1e-15))
    while s * s > x:
        s *= F(999999999, 1000000000)
    return s

# printed decimals are rounded in the safe direction: fdn(x) <= x <= fup(x) exactly
def _fmt(m, k, sign=False):
    s = f"{abs(m) // 10 ** k}.{abs(m) % 10 ** k:0{k}d}"
    return ("-" if m < 0 else ("+" if sign else "")) + s

def fdn(x, k, sign=False):
    return _fmt(math.floor(F(x) * 10 ** k), k, sign)

def fup(x, k, sign=False):
    return _fmt(math.ceil(F(x) * 10 ** k), k, sign)

def eup(x, d=3):  # scientific string >= x > 0
    e = math.floor(math.log10(float(x)))
    m = math.ceil(F(x) / F(10) ** e * 10 ** d)
    return f"{_fmt(m, d)}e{e:+03d}"

def up_double(x):  # smallest double >= the rational x
    v = float(x)
    while F(v) < x:
        v = float(np.nextafter(v, np.inf))
    return v

def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))

def ldl_pd(M):
    """exact test that the symmetric rational matrix M is positive definite."""
    n = len(M); A = [row[:] for row in M]
    for k in range(n):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            if f:
                for j in range(k, n):
                    A[i][j] -= f * A[k][j]
    return True

# ---------------------------------------------------------------- geometry
def ongrid(a):
    a = np.round(np.asarray(a, float) * GRID) / GRID
    return a

class Ref:
    def __init__(self, name, B, X):
        self.name = name
        self.B = ongrid(B); self.x = ongrid(X)
        self.n = len(self.x)
        Bf = [[fr(v) for v in row] for row in self.B]
        self.vol = abs(det3(Bf))
        rho2 = max(sum((sum(s[m] * Bf[m][c] for m in range(3))) ** 2 for c in range(3))
                   for s in itertools.product((1, -1), repeat=3))
        self.rho = sqrt_up(rho2) / 2   # covering radius bound: half the longest diagonal
        # exact inverse (adjugate / det): column m of B^-1 is the reciprocal vector b*_m
        det = det3(Bf)
        cof = lambda r, c: ((Bf[(r + 1) % 3][(c + 1) % 3] * Bf[(r + 2) % 3][(c + 2) % 3])
                            - (Bf[(r + 1) % 3][(c + 2) % 3] * Bf[(r + 2) % 3][(c + 1) % 3]))
        self.Binv = [[cof(c, r) / det for c in range(3)] for r in range(3)]   # Binv[r][c]

    def bonds(self, i, j, R):
        c = self.x[j] - self.x[i]
        Binv = np.linalg.inv(self.B)
        lim = [int(math.ceil((R + np.linalg.norm(c)) * np.linalg.norm(Binv[:, m]))) + 1 for m in range(3)]
        # exact check of the box: |X| <= R, X = c + k B  =>  |k_m| = |(X - c).b*_m| <= (R + |c|) |b*_m|
        cn = sqrt_up(sum(fr(v) ** 2 for v in c))
        for m in range(3):
            assert F(lim[m]) ** 2 >= (F(R) + cn) ** 2 * sum(self.Binv[r][m] ** 2 for r in range(3)), "box too small"
        rng = [np.arange(-l, l + 1) for l in lim]
        K = np.stack(np.meshgrid(*rng, indexing="ij"), -1).reshape(-1, 3).astype(float)
        X = c + K @ self.B
        q = np.einsum("ij,ij->i", X, X)
        keep = (q <= R * R)
        if i == j:
            keep &= np.any(K != 0, axis=1)
        X = X[keep]
        assert np.all(np.round(X * GRID) == X * GRID) and np.all(np.abs(X) < 2.0 ** 20), "bond vectors not exact"
        # sanity: nothing inside R was cut by the box
        assert lim[0] > 1
        return X

def tail_up(ref, R, pw):
    """upper bound, per ordered pair (i,j), of sum_{|X| > R} |X|^-pw over a translate of the lattice."""
    s0 = F(R) - F(1, 10 ** 9) - 2 * ref.rho
    assert s0 > 0
    # integral_{s0}^inf s^-pw (s + rho)^2 ds
    r = ref.rho
    val = s0 ** (3 - pw) / (pw - 3) + 2 * r * s0 ** (2 - pw) / (pw - 2) + r * r * s0 ** (1 - pw) / (pw - 1)
    return 4 * PI_UP * val / ref.vol

def tail_lo(ref, R, pw):
    s1 = F(R) + F(1, 10 ** 9) + 2 * ref.rho
    r = ref.rho
    val = s1 ** (3 - pw) / (pw - 3) - 2 * r * s1 ** (2 - pw) / (pw - 2) + r * r * s1 ** (1 - pw) / (pw - 1)
    return 4 * PI_LO * val / ref.vol

# ---------------------------------------------------------------- energy bounds at the reference
def energy_bounds(ref, R):
    n = ref.n
    s12 = [F(0), F(0)]; s6 = [F(0), F(0)]
    for i in range(n):
        for j in range(n):
            X = ref.bonds(i, j, R)
            q = I(X[:, 0]) * I(X[:, 0]) + I(X[:, 1]) * I(X[:, 1]) + I(X[:, 2]) * I(X[:, 2])
            t = q.recip().pw(3)
            a, b = (t * t).sum(), t.sum()
            s12[0] += a[0]; s12[1] += a[1]; s6[0] += b[0]; s6[1] += b[1]
    np2 = n * n
    lo = (s12[0] - 2 * (s6[1] + np2 * tail_up(ref, R, 6))) / (2 * n)
    hi = (s12[1] + np2 * tail_up(ref, R, 12) - 2 * (s6[0] + np2 * tail_lo(ref, R, 6))) / (2 * n)
    return lo, hi

class _Cell:
    def __init__(self, vol, rho):
        self.vol, self.rho = vol, rho

def hcp_exact_bounds(a2, c2, R):
    """Energy enclosure of an exact HCP crystal with a^2 = a2, c^2 = c2 (doubles), in lattice coordinates.
    Basis a(1,0,0), a(1/2,sqrt3/2,0), c(0,0,1); atoms 0 and (1/3,1/3,1/2).  For n = k (+ (1/3,1/3,1/2)):
    q = a2 (n1^2 + n1 n2 + n2^2) + c2 n3^2 = a2 M1/9 + c2 M3/4 with integers M1, M3 (no rounding of geometry)."""
    A2, C2 = F(a2), F(c2)
    # |n1|, |n2| <= R sqrt(4/(3 a2)),  |n3| <= R / c; k = n - offset, |offset| < 1
    L = [int(math.ceil(R * math.sqrt(4 / (3 * a2)))) + 2, int(math.ceil(R / math.sqrt(c2))) + 2]
    assert F(L[0] - 1) ** 2 >= F(R) ** 2 * 4 / (3 * A2) and F(L[1] - 1) ** 2 >= F(R) ** 2 / C2, "box too small"
    k1, k2, k3 = (a.ravel() for a in np.meshgrid(np.arange(-L[0], L[0] + 1), np.arange(-L[0], L[0] + 1),
                                                np.arange(-L[1], L[1] + 1), indexing="ij"))
    sums = []
    for cross in (False, True):
        if cross:
            m1 = (3 * k1 + 1) ** 2 + (3 * k1 + 1) * (3 * k2 + 1) + (3 * k2 + 1) ** 2; m3 = (2 * k3 + 1) ** 2
        else:
            m1 = 9 * (k1 * k1 + k1 * k2 + k2 * k2); m3 = 4 * k3 * k3
        fl = a2 * m1 / 9 + c2 * m3 / 4                        # float preselection, generous margin
        keep = (fl <= R * R * (1 + 1e-9)) & ((m1 + m3) > 0)
        keep_in = (fl <= R * R * (1 - 1e-9)) & ((m1 + m3) > 0)
        assert np.array_equal(keep, keep_in), "bond too close to the cut-off sphere"
        q = I(a2) * I(m1[keep].astype(float)) / I(9.0) + I(c2) * I(m3[keep].astype(float)) / I(4.0)
        t = q.recip().pw(3)
        sums.append(((t * t).sum(), t.sum()))
    # ordered pairs (0,0),(1,1) give the 'same' sum, (0,1),(1,0) the 'cross' sum
    s12 = [2 * (sums[0][0][e] + sums[1][0][e]) for e in (0, 1)]
    s6 = [2 * (sums[0][1][e] + sums[1][1][e]) for e in (0, 1)]
    vol2 = A2 * A2 * C2 * F(3, 4)
    rho = sqrt_up(3 * A2 + C2) / 2            # half the longest diagonal |b1 + b2 +- b3|
    lo_cell, hi_cell = _Cell(sqrt_lo(vol2), rho), _Cell(sqrt_up(vol2), rho)
    n, np2 = 2, 4
    lo = (s12[0] - 2 * (s6[1] + np2 * tail_up(lo_cell, R, 6))) / (2 * n)
    hi = (s12[1] + np2 * tail_up(lo_cell, R, 12) - 2 * (s6[0] + np2 * tail_lo(hi_cell, R, 6))) / (2 * n)
    return lo, hi

# ---------------------------------------------------------------- polynomial bookkeeping for J and h
def mono(e):
    return tuple(e)

def padd(p, q, c=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + c * v
    return {k: v for k, v in r.items() if v}

def pmul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v}

E = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
Xp = [{E[a]: 1} for a in range(3)]
ONE = {(0, 0, 0): 1}
# columns of S X for (s11, s22, s33, s12, s13, s23)
SX = [
    [Xp[0], {}, {}], [{}, Xp[1], {}], [{}, {}, Xp[2]],
    [Xp[1], Xp[0], {}], [Xp[2], {}, Xp[0]], [{}, Xp[2], Xp[1]],
]
CPOS = [(0, 0), (1, 0), (0, 1)]

def jac(i, j):
    """J[alpha][k] and h[k] = (X^T J)[k] as polynomials in X for the pair (i, j)."""
    c = (CPOS[j][0] - CPOS[i][0], CPOS[j][1] - CPOS[i][1])
    J = [[None] * 12 for _ in range(3)]
    for a in range(3):
        for p in range(6):
            J[a][p] = SX[p][a]
        for m in range(2):
            for b in range(3):
                J[a][6 + 3 * m + b] = {(0, 0, 0): c[m]} if (a == b and c[m]) else {}
    h = [{} for _ in range(12)]
    for k in range(12):
        for a in range(3):
            h[k] = padd(h[k], pmul(Xp[a], J[a][k]))
    return J, h

def needed():
    """monomials needed for weights a (J^T J), b (h h^T), and phi' (h)."""
    ma, mb, mg = set(), set(), set()
    for i in range(3):
        for j in range(3):
            J, h = jac(i, j)
            for k in range(12):
                mg |= set(h[k])
                for l in range(12):
                    mb |= set(pmul(h[k], h[l]))
                    for a in range(3):
                        ma |= set(pmul(J[a][k], J[a][l]))
    return sorted(ma), sorted(mb), sorted(mg)

# ---------------------------------------------------------------- the certificate
class PairData:
    pass

def prepare(ref, RA, RG):
    """bond data for every ordered pair; monomials of X as intervals."""
    MA, MB, MG = needed()
    allm = sorted(set(MA) | set(MB) | set(MG))
    data = {}
    for i in range(ref.n):
        for j in range(ref.n):
            X = ref.bonds(i, j, RG)
            d = PairData()
            Xi = [I(X[:, a]) for a in range(3)]
            q = Xi[0] * Xi[0] + Xi[1] * Xi[1] + Xi[2] * Xi[2]
            d.q = q
            d.inA = (X[:, 0] ** 2 + X[:, 1] ** 2 + X[:, 2] ** 2) <= RA * RA
            d.dph = dphi(q)
            # monomials up to degree 2 on all bonds (for g), up to 4 on bonds inside RA
            cache = {(0, 0, 0): I(np.ones(len(X)))}
            for m in sorted(allm, key=sum):
                if m in cache:
                    continue
                a = next(a for a in range(3) if m[a] > 0)
                prev = list(m); prev[a] -= 1
                cache[m] = cache[tuple(prev)] * Xi[a]
            d.mono = cache
            d.N = len(X)
            data[(i, j)] = d
    return data

def sub(iv, mask):
    return I(iv.lo[mask], iv.hi[mask])

def gradient(ref, data, RG):
    """interval enclosure of g (12) and a bound t_g on the tail in the dual W-norm."""
    g = [[F(0), F(0)] for _ in range(12)]
    n = ref.n
    for (i, j), d in data.items():
        J, h = jac(i, j)
        for k in range(12):
            for m, cf in h[k].items():
                lo, hi = (d.dph * d.mono[m]).sum()
                lo, hi = (cf * lo, cf * hi) if cf > 0 else (cf * hi, cf * lo)
                g[k][0] += 2 * lo / (2 * n); g[k][1] += 2 * hi / (2 * n)
    # tail: |2 phi'(q0) X.w| <= 12 |X|^-8 |X| sqrt(2|X|^2+4) |delta|_W <= 12 sqrt(2) |X|^-6 (1 + 2/R^2)^(1/2) |delta|_W
    Rf = F(RG) - F(1, 10 ** 9)
    fac = sqrt_up(2 * (1 + 2 / Rf ** 2)) * 12
    tg = n * n * fac * tail_up(ref, RG, 6) / (2 * n)
    return g, tg

def matrix(ref, data, RA, sig, tau, etafac=1.0):
    """interval enclosure of A on R(sig, tau) from bonds |X| <= RA, plus tail constant t_A."""
    n = ref.n
    A = [[[F(0), F(0)] for _ in range(12)] for _ in range(12)]
    for (i, j), d in data.items():
        mask = d.inA
        q = sub(d.q, mask)
        r = q.sqrt()
        eps = I(np.full(len(r.lo), sig)) + (0.0 if i == j else tau * r.recip())
        assert np.all(eps.hi < 0.5)
        dph = sub(d.dph, mask)
        one = I(np.ones(len(r.lo)))
        f_lo = (one - eps) * (one - eps); f_hi = (one + eps) * (one + eps)
        qlo, qhi = q * f_lo, q * f_hi
        # lower bound kappa for D on [Delta_min, Delta_max]
        q3hi, q3lo = qhi.pw(3), qlo.pw(3)
        dec = q3hi.hi < 2.8      # phi''' < 0 on the whole range: D decreasing, min at Delta_max
        inc = q3lo.lo > 2.8      # phi''' > 0: min at Delta_min
        kap = np.full(len(r.lo), PHI2_MIN)
        for sel, qe in ((dec, qhi), (inc, qlo)):
            if not np.any(sel):
                continue
            q0s, qes = sub(q, sel), sub(qe, sel)
            Dl = qes - q0s
            num = phi(qes) - phi(q0s) - dphi(q0s) * Dl
            Dv = 2.0 * num / (Dl * Dl) if np.all((Dl * Dl).lo > 0) else None
            crude = ddphi(qes)                     # phi'' at the far end is also a valid lower bound
            best = crude.lo if Dv is None else np.maximum(Dv.lo, crude.lo)
            kap[sel] = np.maximum(best, PHI2_MIN)
        kap = nd(kap)  # tiny safety
        pos = kap >= 0
        eta = np.where(pos, np.minimum(etafac * eps.hi, 0.9), np.maximum(eps.hi / 2, 1e-3))
        eta = I(eta)
        K = I(kap)
        e2q = eps * eps * q
        # a = phi' + kap/2 * (-(1/eta-1) e2q) [kap>=0]  or  phi' + kap/2 * (1+1/eta) e2q [kap<0]
        ce = I(np.where(pos, -1.0, 1.0)) * (one / eta + I(np.where(pos, -1.0, 1.0)))
        a = dph + 0.5 * K * ce * e2q
        b = 2.0 * K * (one + I(np.where(pos, -1.0, 1.0)) * eta)
        J, h = jac(i, j)
        cacheA, cacheB = {}, {}
        for k in range(12):
            for l in range(k, 12):
                pa = {}
                for al in range(3):
                    pa = padd(pa, pmul(J[al][k], J[al][l]))
                pb = pmul(h[k], h[l])
                lo = hi = F(0)
                for (pp, w, cache) in ((pa, a, cacheA), (pb, b, cacheB)):
                    for m, cf in pp.items():
                        if m not in cache:
                            cache[m] = (w * sub(d.mono[m], mask)).sum()
                        mlo, mhi = cache[m]
                        if cf > 0:
                            lo += cf * mlo; hi += cf * mhi
                        else:
                            lo += cf * mhi; hi += cf * mlo
                A[k][l][0] += lo / (2 * n); A[k][l][1] += hi / (2 * n)
    for k in range(12):
        for l in range(k):
            A[k][l] = A[l][k]
    # tail beyond RA: only the negative part of kap/2 Delta^2; phi'(q0) |w|^2 >= 0 there is dropped
    Rf = F(RA) - F(1, 10 ** 9)
    epsmax = F(sig) + F(tau) / Rf
    q0min = (Rf * (1 - epsmax)) ** 2
    assert q0min > F(3) / 2  # phi'' < 0 and phi' > 0 in the tail
    etat = epsmax / 2
    K = 24 * (1 - epsmax) ** -10 * (4 * (1 + etat) + (1 + 1 / etat) * epsmax ** 2) * (1 + 2 / Rf ** 2)
    # per bond: |kap|/2 [4(1+eta)+(1+1/eta)eps^2] |X|^2 |w|^2 with |kap| <= 24 q_lo^-5, |w|^2 <= (2|X|^2+4)|delta|_W^2
    tA = n * n * K * tail_up(ref, RA, 6) / (2 * n)
    return A, tA

W = [1, 1, 1, 2, 2, 2, 1, 1, 1, 1, 1, 1]

def certify(ref, data, RA, RG, sig, tau, E0, g, tg):
    import os
    A, tA = matrix(ref, data, RA, sig, tau, float(os.environ.get("ETAFAC", 1.0)))
    mid = [[(A[k][l][0] + A[k][l][1]) / 2 for l in range(12)] for k in range(12)]
    rad2 = sum(((A[k][l][1] - A[k][l][0]) / 2) ** 2 for k in range(12) for l in range(12))
    rF = sqrt_up(rad2)
    shift = rF + tA     # A >= mid - (rF + tA) W   (|delta|^2 <= |delta|_W^2)
    # largest mu (on a grid) with mid - (shift + mu) W PD, by bisection in floats then exact check
    def ok(mu):
        M = [[mid[k][l] - ((shift + mu) * W[k] if k == l else 0) for l in range(12)] for k in range(12)]
        return ldl_pd(M)
    # floating-point estimate of the generalised eigenvalue, then an exact LDL check slightly below it
    Mf = np.array([[float(mid[k][l]) for l in range(12)] for k in range(12)])
    Wh = np.diag([1 / math.sqrt(w) for w in W])
    lam = np.linalg.eigvalsh(Wh @ Mf @ Wh)[0] - float(shift)
    mu = None
    for slack in (1e-9, 1e-7, 1e-5, 1e-3, 1e-1):
        m = F(lam - slack * (1 + abs(lam))).limit_denominator(10 ** 12)
        if ok(m):
            mu = m; break
    if mu is None:
        return None
    gW2 = sum(max(abs(g[k][0]), abs(g[k][1])) ** 2 / W[k] for k in range(12))
    gW = sqrt_up(gW2) + tg
    D = sqrt_up(3 * F(sig) ** 2 + 2 * F(tau) ** 2)
    if mu > 0:
        loss = min(gW ** 2 / (4 * mu), gW * D)
    else:
        loss = gW * D - mu * D * D
    return dict(mu=mu, tA=tA, rF=rF, gW=gW, loss=loss, low=E0[0] - loss)

# ---------------------------------------------------------------- references
def sums_float(B, X, R):
    """floating point A12, A6 per atom (each pair once is applied by the caller), with r^-6 tail estimate."""
    n = len(X); a12 = a6 = 0.0
    vol = abs(np.linalg.det(B))
    Binv = np.linalg.inv(B)
    for i in range(n):
        for j in range(n):
            c = X[j] - X[i]
            lim = [int(math.ceil((R + np.linalg.norm(c)) * np.linalg.norm(Binv[:, m]))) + 1 for m in range(3)]
            K = np.stack(np.meshgrid(*[np.arange(-l, l + 1) for l in lim], indexing="ij"), -1).reshape(-1, 3)
            Y = c + K @ B
            q = np.einsum("ij,ij->i", Y, Y)
            m = (q <= R * R) & (q > 1e-12)
            t = q[m] ** -3
            a12 += np.sum(t * t); a6 += np.sum(t) + 4 * math.pi / (3 * vol * R ** 3)
    return a12 / (2 * n), a6 / (2 * n)

def nine_r(H, d, t=1.0):
    a1 = np.array([1.0, 0, 0]); a2 = np.array([0.5, S3 / 2, 0]); sh = (a1 + a2) / 3
    B = np.array([a1, a2, sh + [0, 0, 3 * H]])
    X = np.array([[0, 0, 0], [sh[0], sh[1], H + d], [0, 0, 2 * H - d]])
    return t * B, t * X

def hcp(ca, t=1.0):
    B = np.array([[1.0, 0, 0], [0.5, S3 / 2, 0], [0, 0, ca]])
    X = np.array([[0, 0, 0], [0.5, S3 / 6, ca / 2]])
    return t * B, t * X

def best_scale(B, X, R=30):
    a12, a6 = sums_float(B, X, R)
    return (a12 / a6) ** (1 / 6), -a6 * a6 / a12

def fcc_refs(t):
    Bf = t * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float) / math.sqrt(2)
    out = []
    hnfs = []
    for a, d_, f in ((3, 1, 1), (1, 3, 1), (1, 1, 3)):
        for b in range(d_):
            for c in range(f):
                for e in range(f):
                    hnfs.append(np.array([[a, b, c], [0, d_, e], [0, 0, f]]))
    assert len(hnfs) == 13
    for idx, Hm in enumerate(hnfs):
        # reduce: three shortest independent sublattice vectors forming a basis
        Bs = Hm @ Bf
        K = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 3, indexing="ij"), -1).reshape(-1, 3)
        V = K @ Bs
        V = V[np.argsort(np.einsum("ij,ij->i", V, V), kind="stable")][1:]
        basis = []
        for v in V:
            M = np.array(basis + [v])
            if np.linalg.matrix_rank(M, tol=1e-9) == len(M):
                basis.append(v)
            if len(basis) == 3:
                break
        Bred = np.array(basis)
        assert abs(abs(np.linalg.det(Bred)) - abs(np.linalg.det(Bs))) < 1e-9
        # coset representatives 0, g, 2g with g a basis vector of FCC outside the sublattice
        Hinv = np.linalg.inv(Hm)
        gvec = None
        for m in range(3):
            e = np.zeros(3); e[m] = 1
            if np.any(np.abs((e @ Hinv) - np.round(e @ Hinv)) > 1e-9):
                gvec = Bf[m]; break
        X = np.array([0 * gvec, gvec, 2 * gvec])
        out.append(("fcc3-" + "".join(str(v) for v in Hm[np.triu_indices(3)]), Bred, X))
    return out

def relax():
    from scipy.optimize import minimize
    f = lambda p: best_scale(*nine_r(p[0], p[1]))[1]
    h0 = math.sqrt(2 / 3)
    r = minimize(f, [h0, 0.0], method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-14, "maxiter": 400})
    H, d = r.x
    t, e = best_scale(*nine_r(H, d))
    print(f"9R: H = {H:.12f}  d = {d:.6e}  scale = {t:.12f}  E = {e:.10f}  (float, R=30 + tail estimate)")
    g = lambda p: best_scale(*hcp(p[0]))[1]
    r = minimize(g, [1.633], method="Nelder-Mead", options={"xatol": 1e-11, "fatol": 1e-15})
    ca = r.x[0]
    t2, e2 = best_scale(*hcp(ca))
    print(f"HCP: c/a = {ca:.12f}  scale = {t2:.12f}  E = {e2:.10f}")
    tf, ef = best_scale(np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float) / math.sqrt(2), np.zeros((1, 3)))
    print(f"FCC: scale = {tf:.12f}  E = {ef:.10f}")

# parameters from `relax` (floating point; any nearby values would do, the certificate is computed at them)
P9R = dict(H=0.816420066, d=1.01e-5, t=0.971260429)
PHCP = dict(ca=1.632763304938, t=0.971273859360)
PFCC = dict(t=0.971230848)

def control(sig=0.04, tau=0.04, RA=30.0, RG=52.0, Rf=24.0, trials=40):
    """floating-point control: random delta in R(sig, tau); compare the true energy change (direct sums,
    same truncation radius for both arrangements) with g.delta + delta^T A delta."""
    B, X = nine_r(P9R["H"], P9R["d"], P9R["t"])
    ref = Ref("9R", B, X)
    data = prepare(ref, RA, RG)
    g, tg = gradient(ref, data, RG)
    A, tA = matrix(ref, data, RA, sig, tau)
    Am = np.array([[float((A[k][l][0] + A[k][l][1]) / 2) for l in range(12)] for k in range(12)]) - float(tA) * np.diag(W)
    gm = np.array([float((g[k][0] + g[k][1]) / 2) for k in range(12)])
    def efix(Bm, Xm):
        a12, a6 = sums_float(Bm, Xm, Rf)
        return a12 - 2 * a6
    e0 = efix(ref.B, ref.x)
    rng = np.random.default_rng(1)
    worst = np.inf
    for t in range(trials):
        S = rng.normal(size=(3, 3)); S = (S + S.T) / 2
        S *= sig * rng.uniform(0.2, 1.0) / np.linalg.norm(S, 2)
        d = rng.normal(size=(2, 3))
        u = np.vstack([np.zeros(3), d])
        dm = max(np.linalg.norm(u[i] - u[j]) for i in range(3) for j in range(3))
        u *= tau * rng.uniform(0.2, 1.0) / dm
        M = np.eye(3) + S
        e1 = efix(ref.B @ M, ref.x @ M + u)       # rows: x -> (I+S) x  (S symmetric)
        dl = np.array([S[0, 0], S[1, 1], S[2, 2], S[0, 1], S[0, 2], S[1, 2], *u[1], *u[2]])
        bound = gm @ dl + dl @ Am @ dl
        worst = min(worst, (e1 - e0) - bound)
        print(f"trial {t:2d}: dE = {e1 - e0:+.6e}  bound = {bound:+.6e}  dE - bound = {(e1 - e0) - bound:+.3e}")
    print(f"min (dE - bound) over {trials} trials = {worst:+.3e}  (floating point; >= 0 expected)")

def main():
    if len(sys.argv) > 1 and sys.argv[1] == "relax":
        relax(); return
    if len(sys.argv) > 1 and sys.argv[1] == "control":
        control(); return
    import os
    RG, RA = float(os.environ.get("RG", 52)), float(os.environ.get("RA", 30))
    # radii given as decimals; the certificate is computed at the smallest doubles >= them (larger region)
    pairs = [tuple(F(v) for v in s.split(",")) for s in sys.argv[2:]] or [(F("0.01"), F("0.01"))]
    t0 = time.time()
    # exact HCP (no rounding of the hexagonal geometry): a^2, c^2 are doubles on the grid
    a2 = float(ongrid(PHCP["t"] ** 2)); c2 = float(ongrid((PHCP["ca"] * PHCP["t"]) ** 2))
    eh = hcp_exact_bounds(a2, c2, RG)
    print(f"exact HCP, a^2 = {a2!r}, c^2 = {c2!r} (c/a ~ {math.sqrt(c2 / a2):.12f}): "
          f"{fdn(eh[0], 12)} <= E <= {fup(eh[1], 12)}")
    U_HCP = eh[1]
    refs = [("9R",) + nine_r(P9R["H"], P9R["d"], P9R["t"])] + fcc_refs(PFCC["t"])
    only = os.environ.get("REFS")
    if only:
        refs = [r for r in refs if r[0] in only.split(",")]
    for name, B, X in refs:
        ref = Ref(name, B, X)
        e0 = energy_bounds(ref, RG)
        data = prepare(ref, RA, RG)
        g, tg = gradient(ref, data, RG)
        gW = sqrt_up(sum(max(abs(g[k][0]), abs(g[k][1])) ** 2 / W[k] for k in range(12)))
        print(f"\n[{name}] vol {float(ref.vol):.9f} rho {float(ref.rho):.6f}  "
              f"E0 in [{fdn(e0[0], 12)}, {fup(e0[1], 12)}]  |g|_W* <= {eup(gW)} + tail {eup(tg)}"
              f"   ({time.time() - t0:.0f}s)", flush=True)
        if os.environ.get("SCAN"):
            # bisection along lines (sig, tau) = (a s, b s); report the largest s with a checked certificate
            for spec in os.environ["SCAN"].split(";"):
                a_, b_ = (float(v) for v in spec.split(","))
                good, bad = 0.0, None
                s = 0.03
                for _ in range(9):
                    sig, tau = max(a_ * s, 0.002), max(b_ * s, 0.002)
                    c = certify(ref, data, RA, RG, sig, tau, e0, g, tg)
                    okk = c is not None and c["low"] > U_HCP
                    if okk:
                        good, best = s, c
                    else:
                        bad = s
                    s = (good + bad) / 2 if bad is not None else s * 1.5
                if good:
                    sig, tau = max(a_ * good, 0.002), max(b_ * good, 0.002)
                    # printed radii are rounded DOWN: the printed region lies inside the tested one
                    print(f"  line ({a_},{b_}): PROVED at sig {fdn(sig, 5)} tau {fdn(tau, 5)}"
                          f"  (tested {sig!r}, {tau!r})  mu {fdn(best['mu'], 4, True)}"
                          f"  E >= {fdn(best['low'], 10)}   ({time.time() - t0:.0f}s)", flush=True)
                else:
                    print(f"  line ({a_},{b_}): nothing proved", flush=True)
            continue
        for sd, td in pairs:
            sig, tau = up_double(sd), up_double(td)
            c = certify(ref, data, RA, RG, sig, tau, e0, g, tg)
            if c is None:
                print(f"  sig {sd} tau {td}: matrix far from PD"); continue
            verdict = "PROVED E > E_HCP" if c["low"] > U_HCP else "not proved"
            print(f"  sig {float(sd)} tau {float(td)} (tested at doubles >= these): mu {fdn(c['mu'], 5, True)}"
                  f" (tail {eup(c['tA'])}, rad {eup(c['rF'], 1)})  loss {eup(c['loss'])}  E >= {fdn(c['low'], 10)}"
                  f"  -> {verdict}   ({time.time() - t0:.0f}s)", flush=True)
        if name.startswith("fcc3") and "--allfcc" not in sys.argv:
            pass

if __name__ == "__main__":
    main()
