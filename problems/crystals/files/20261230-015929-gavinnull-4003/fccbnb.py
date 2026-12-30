"""Rigorous check that FCC maximises R(L) = E(L,3)^2 / E(L,6) over Bravais lattices
(equivalently: free-scale LJ energy -R/2 is minimal at FCC) on the compact reduced region
  x = (b, c, d, e, f),  Gram G = [[1, f, e], [f, b, d], [e, d, c]],
  1 <= b <= 4, b <= c <= 6.25, |d| <= b/2, 0 <= e, f <= 1/2,
  1 + b + 2(s1 e + s2 d + s1 s2 f) >= 0  (s1, s2 = +-1).
E(L,3) = sum |p|^-6 = Z3, E(L,6) = sum |p|^-12 = Z6 (Epstein, exponent 2s).

Arithmetic: IEEE double, every operation rounded outward with nextafter; exp is our own
validated routine (range reduction + Taylor with remainder) built from + - * / only; the
only libm value used is math.log(2.0) as LN2_LO (see there).  sqrt is IEEE correctly rounded.
Exact q = c0 + A.x needs x on the 2^-20 dyadic grid (the bnb driver guarantees this);
point bounds at non-dyadic decimal inputs (selftest / xcheck) are numerical controls only.

Ewald split with parameter alpha = sigma^2, beta = pi*alpha, integer s:
  Z_s = sum_{p != 0} |p|^-2s Q_s(beta |p|^2)            (real space, Q_m(y) = e^-y sum_{j<m} y^j/j!)
      + C_s D^-1/2 - c_s                               (k = 0 term and t-integral)
      + (pi^s/Gamma(s)) D^-1/2 sum_{k != 0} R_s(|k|^2) (reciprocal, R_s > 0)
  C_s = pi^s alpha^(s-3/2) / (Gamma(s) (s-3/2)),  c_s = pi^s alpha^s / (Gamma(s) s),
  R_s(K) = int_0^alpha t^(s-5/2) exp(-pi K / t) dt,  D = det G.
"""
import math, sys, itertools, time, json
import numpy as np
from fractions import Fraction as Fr

INF = float("inf")
nu_ = math.nextafter
def dn(x): return nu_(x, -INF)
def upf(x): return nu_(x, INF)

# ---------------------------------------------------------------- scalar intervals
class I:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        if hi is None:
            if isinstance(lo, Fr):
                f = float(lo); self.lo = dn(f); self.hi = upf(f); return
            hi = lo
        self.lo = float(lo); self.hi = float(hi)
    def __add__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(dn(s.lo + o.lo), upf(s.hi + o.hi))
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o):
        o = o if isinstance(o, I) else I(o)
        return I(dn(s.lo - o.hi), upf(s.hi - o.lo))
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o)
        ps = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi)
        return I(dn(min(ps)), upf(max(ps)))
    __rmul__ = __mul__
    def inv(s):
        assert s.lo > 0 or s.hi < 0, "division by interval containing 0"
        return I(dn(1.0 / s.hi), upf(1.0 / s.lo))
    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o)
        return s * o.inv()
    def __rtruediv__(s, o): return I(o) * s.inv()
    def sqrt(s):
        assert s.lo >= 0
        return I(dn(math.sqrt(s.lo)), upf(math.sqrt(s.hi)))
    def sq(s):
        if s.lo >= 0: return I(dn(s.lo * s.lo), upf(s.hi * s.hi))
        if s.hi <= 0: return I(dn(s.hi * s.hi), upf(s.lo * s.lo))
        return I(0.0, upf(max(s.lo * s.lo, s.hi * s.hi)))
    def mag(s): return max(abs(s.lo), abs(s.hi))
    def mid(s): return 0.5 * (s.lo + s.hi)
    def __repr__(s): return "[%.17g, %.17g]" % (s.lo, s.hi)

PI = I(math.pi, upf(math.pi))           # math.pi < pi < next float
LN2_LO, LN2_HI = math.log(2.0), upf(math.log(2.0))   # assumes math.log(2.0) == 0x1.62e42fefa39efp-1 < ln 2 (checked on the run machine)

def fact(n): return math.factorial(n)

# ---------------------------------------------------------------- vector outward rounding
def vdn(x): return np.nextafter(x, -INF)
def vup(x): return np.nextafter(x, INF)

NT = 32
_C = [Fr(1, fact(j)) for j in range(NT + 1)]
C_LO = np.array([dn(float(c)) for c in _C]); C_HI = np.array([upf(float(c)) for c in _C])

def exp_pos(y):
    """y >= 0 float array (exact values).  Returns L <= e^y <= U."""
    k = np.floor(y / LN2_LO) - 1.0
    k[k < 0] = 0.0
    tl = vdn(y - vup(k * LN2_HI)); th = vup(y - vdn(k * LN2_LO))
    tl = np.where(k == 0, y, tl); th = np.where(k == 0, y, th)
    assert np.all(tl >= 0) and np.all(th <= 2.2)
    pl = np.full_like(y, C_LO[NT]); ph = np.full_like(y, C_HI[NT])
    for j in range(NT - 1, -1, -1):
        pl = vdn(vdn(pl * tl) + C_LO[j]); ph = vup(vup(ph * th) + C_HI[j])
    # Taylor remainder <= th^(NT+1)/(NT+1)! e^th <= 1e-25 e^t  ->  inflate by 2^-50
    ph = vup(ph * (1.0 + 2.0 ** -50))
    ki = k.astype(np.int64)
    return np.ldexp(pl, ki), np.ldexp(ph, ki)


def poly_m(y, m, upward):
    """sum_{j<m} y^j / j!  (positive coefficients, y >= 0)."""
    if upward:
        p = np.full_like(y, C_HI[m - 1])
        for j in range(m - 2, -1, -1): p = vup(vup(p * y) + C_HI[j])
    else:
        p = np.full_like(y, C_LO[m - 1])
        for j in range(m - 2, -1, -1): p = vdn(vdn(p * y) + C_LO[j])
    return p

def qpow_neg(q, a, upward):
    """q^-a for exact positive float q."""
    if upward:
        p = q.copy()
        for _ in range(a - 1): p = vdn(p * q)
        return vup(1.0 / p)
    p = q.copy()
    for _ in range(a - 1): p = vup(p * q)
    return vdn(1.0 / p)

def kern(a, m, q, beta, upward):
    """bound of q^-a Q_m(beta q) (decreasing in q and in beta); beta interval."""
    if upward:
        y = vdn(beta.lo * q); y = np.maximum(y, 0.0); yh = vup(beta.hi * q)
        e = vup(1.0 / exp_pos(y)[0])
        return vup(vup(qpow_neg(q, a, True) * e) * poly_m(yh, m, True))
    y = vup(beta.hi * q); yl = np.maximum(vdn(beta.lo * q), 0.0)
    e = vdn(1.0 / exp_pos(y)[1])
    return vdn(vdn(qpow_neg(q, a, False) * e) * poly_m(yl, m, False))

def ssum(arr, upward):
    """rigorous bound of the exact sum of float array."""
    n = arr.size
    if n == 0: return 0.0
    s = float(np.sum(arr)); a = float(np.sum(np.abs(arr)))
    err = upf(upf(a * 1.01) * (n * 2.0 ** -52))
    return upf(s + err) if upward else dn(s - err)

def wsum(vals_lo, vals_hi, w):
    """interval of sum_n w_n v_n with v_n in [lo_n, hi_n], integer weights w_n (exact floats)."""
    pos = w > 0
    lo_terms = np.where(pos, vdn(w * vals_lo), vdn(w * vals_hi))
    hi_terms = np.where(pos, vup(w * vals_hi), vup(w * vals_lo))
    return I(ssum(lo_terms, False), ssum(hi_terms, True))

# ---------------------------------------------------------------- determinant and its derivatives
def det_parts(b, c, d, e, f):
    """interval D, gradient (5), Hessian (5x5) of D in x=(b,c,d,e,f)."""
    D = b * c - d * d - f * f * c + 2 * d * e * f - e * e * b
    g = [c - e * e, b - f * f, -2 * d + 2 * e * f, 2 * d * f - 2 * e * b, -2 * f * c + 2 * d * e]
    Z = I(0.0)
    H = [[Z] * 5 for _ in range(5)]
    def put(i, j, v): H[i][j] = v; H[j][i] = v
    put(0, 1, I(1.0)); put(0, 3, -2 * e); put(1, 4, -2 * f)
    put(2, 2, I(-2.0)); put(2, 3, 2 * f); put(2, 4, 2 * e)
    put(3, 3, -2 * b); put(3, 4, 2 * d); put(4, 4, -2 * c)
    return D, g, H

def dinvsqrt(D, g, H):
    """value, gradient, Hessian of D^-1/2."""
    r = D.sqrt().inv()                     # D^-1/2
    r3 = r * r * r; r5 = r3 * r * r
    gv = [I(-0.5) * r3 * gi for gi in g]
    Hv = [[I(0.75) * r5 * g[i] * g[j] - I(0.5) * r3 * H[i][j] for j in range(5)] for i in range(5)]
    return r, gv, Hv

def gram_np(x):
    b, c, d, e, f = x
    return np.array([[1, f, e], [f, b, d], [e, d, c]], float)

def chol_pd(Mi):
    """Mi: 5x5 (or nxn) list of I.  True if every symmetric matrix in the box is PD (interval LDL^T)."""
    n = len(Mi)
    A = [[Mi[i][j] for j in range(n)] for i in range(n)]
    for k in range(n):
        if A[k][k].lo <= 0: return False
        for i in range(k + 1, n):
            l = A[i][k] / A[k][k]
            for j in range(k + 1, n):
                A[i][j] = A[i][j] - l * A[k][j]
    return True

def lam_min_lo(Gi):
    """rigorous lower bound for lambda_min of all matrices in interval 3x3 Gram box Gi."""
    mid = np.array([[Gi[i][j].mid() for j in range(3)] for i in range(3)])
    lam = float(np.linalg.eigvalsh(mid)[0])
    for fac in (0.98, 0.9, 0.7, 0.4, 0.1):
        t = lam * fac
        if t <= 0: break
        if chol_pd([[Gi[i][j] - (t if i == j else 0.0) for j in range(3)] for i in range(3)]):
            return t
    return 0.0

# ---------------------------------------------------------------- tail bounds
def tail_real(a, m, r2, beta, delta2):
    """upper bound of sum_{|p|^2 > r2} |p|^-2a Q_m(beta |p|^2) for a lattice with min distance^2 >= delta2."""
    r = I(r2).sqrt(); b = beta
    y = b * r2
    assert y.lo >= 2 * (m - 1)
    K1 = 2 * m - 2 * a; K2 = K1 + 2
    def piece(coef, K):
        den = I(2.0) * b * r - I(max(K, 0)) / r
        assert den.lo > 0
        rk = I(1.0)
        for _ in range(abs(K)): rk = rk * r
        if K < 0: rk = rk.inv()
        return coef * rk / den
    e = I(0.0, upf(1.0 / exp_pos(np.array([y.lo]))[0][0]))
    bm = I(1.0)
    for _ in range(m - 1): bm = bm * b
    pre = I(27.0) / (I(delta2) * I(delta2).sqrt()) * bm / I(Fr(fact(m - 1)))
    return (pre * e * (piece(I(4.0 * a), K1) + piece(I(2.0) * b, K2))).hi

def recip_sum(j, gamma, kappa2):
    """upper bound of sum_{k != 0} |k|^2j exp(-gamma |k|^2) over a lattice with min^2 >= kappa2."""
    k = I(kappa2).sqrt()
    y = gamma * kappa2
    assert y.lo >= j + 1
    e = I(0.0, upf(1.0 / exp_pos(np.array([y.lo]))[0][0]))
    kk = I(1.0)
    for _ in range(2 * j + 4): kk = kk * k
    den = I(2.0) * gamma * k - I(2 * j + 4) / k
    assert den.lo > 0
    return (I(27.0) / (k * k * k) * I(2.0) * gamma * kk * e / den).hi

# ---------------------------------------------------------------- lattice point sets
def cand_vectors(M):
    r = [np.arange(-M[i], M[i] + 1) for i in range(3)]
    N = np.array(np.meshgrid(*r, indexing="ij")).reshape(3, -1).T
    # half space: first nonzero coordinate positive
    keep = (N[:, 0] > 0) | ((N[:, 0] == 0) & (N[:, 1] > 0)) | ((N[:, 0] == 0) & (N[:, 1] == 0) & (N[:, 2] > 0))
    return N[keep]

def coeffs(N):
    n1, n2, n3 = N.T.astype(float)
    A = np.stack([n2 * n2, n3 * n3, 2 * n2 * n3, 2 * n1 * n3, 2 * n1 * n2], 1)
    return n1 * n1, A

def q_range(c0, A, lo, hi):
    """exact min/max of q_n(x) = c0 + A.x over the box, provided lo, hi are on the 2^-20 dyadic grid."""
    ql = c0 + np.where(A > 0, A * lo, A * hi).sum(1)
    qh = c0 + np.where(A > 0, A * hi, A * lo).sum(1)
    return ql, qh

# ---------------------------------------------------------------- Ewald pieces on a box
SIG_DEN = 256

class BoxData:
    pass

def prepare(lo, hi):
    """common data for a box (lo, hi arrays of 5 dyadics).  Returns None if not certifiably PD."""
    X = [I(lo[i], hi[i]) for i in range(5)]
    b, c, d, e, f = X
    Gi = [[I(1.0), f, e], [f, b, d], [e, d, c]]
    lam = lam_min_lo(Gi)
    if lam <= 0: return None
    D, gD, HD = det_parts(b, c, d, e, f)
    if D.lo <= 0: return None
    # dual minimum: kappa^2 >= min( min_{|m|^2<=3} m^T adj m / D_hi ,  4 / lambda_max_hi )
    adj = [[c * b - d * d, -(f * c - d * e), f * d - b * e],
           [-(f * c - e * d), c - e * e, -(d - e * f)],
           [f * d - e * b, -(d - f * e), b - f * f]]
    kap = INF
    for m in itertools.product((-1, 0, 1), repeat=3):
        if m <= (0, 0, 0): continue
        v = I(0.0)
        for i in range(3):
            for j in range(3):
                if m[i] and m[j]: v = v + I(m[i] * m[j]) * adj[i][j]
        kap = min(kap, (v / D).lo)
    gers = max(sum(Gi[i][j].mag() for j in range(3)) for i in range(3))
    kap = min(kap, dn(4.0 / upf(gers)))
    if kap <= 0: return None
    B = BoxData()
    B.X, B.lam, B.D, B.kap2 = X, lam, D, kap
    # alpha = sigma^2 with pi*kappa2/alpha >= 21
    sig = math.floor(math.sqrt(math.pi * kap / 21.5) * SIG_DEN) / SIG_DEN
    sig = min(sig, 0.5)
    if sig <= 0: return None
    B.sig = I(sig); B.alpha = I(sig) * I(sig); B.beta = PI * B.alpha
    B.r2 = math.ceil(31.0 / (math.pi * B.alpha.lo) * 64) / 64.0   # beta r2 >= 31
    # enumeration bound |n_i| <= r sqrt(G^-1_ii)
    M = []
    for i in range(3):
        gii = (adj[i][i] / D).hi
        M.append(int(math.floor(math.sqrt(B.r2 * gii) * (1 + 1e-12))) + 1)
    if np.prod([2 * m + 1 for m in M]) > 3_000_000: return None
    N = cand_vectors(M)
    c0, A = coeffs(N)
    ql, qh = q_range(c0, A, np.asarray(lo, float), np.asarray(hi, float))
    sel = ql <= B.r2
    B.c0, B.A, B.ql, B.qh = c0[sel], A[sel], ql[sel], qh[sel]
    if B.ql.size == 0 or B.ql.min() <= 0: return None
    B.delta2 = float(B.ql.min())
    B.gD, B.HD = gD, HD
    return B

def gamma_int(s): return float(fact(s - 1))

def const_terms(s, sig):
    """C_s, c_s as intervals."""
    p = I(1.0)
    for _ in range(s): p = p * PI
    sg = sig
    a_pow = I(1.0)
    for _ in range(2 * s - 3): a_pow = a_pow * sg     # alpha^(s-3/2) = sigma^(2s-3)
    Cs = p * a_pow / (I(gamma_int(s)) * I(Fr(2 * s - 3, 2)))
    a_s = I(1.0)
    for _ in range(2 * s): a_s = a_s * sg
    cs = p * a_s / (I(gamma_int(s)) * I(float(s)))
    return Cs, cs, p

def remainder_value(s, B, Dlo_inv_sqrt):
    """upper bound of (real tail + reciprocal) for Z_s on the box (both are >= 0)."""
    t = tail_real(s, s, B.r2, B.beta, B.delta2)
    gam = PI / B.alpha
    Cs, cs, pis = const_terms(s, B.sig)
    a_pow = Cs * I(gamma_int(s)) * I(Fr(2 * s - 3, 2)) / pis      # alpha^(s-3/2)
    rec = (pis / I(gamma_int(s)) * Dlo_inv_sqrt * a_pow / I(Fr(2 * s - 3, 2)) * I(recip_sum(0, gam, B.kap2))).hi
    return upf(t + rec)

def sums_center(s, B, xc):
    """P_s(c), grad P_s(c) at exact centre xc (dyadics)."""
    qc = B.c0 + B.A @ xc            # exact
    w = np.full(qc.shape, 2.0)
    vl = kern(s, s, qc, B.beta, False); vh = kern(s, s, qc, B.beta, True)
    val = wsum(vl, vh, w)
    dl = kern(s + 1, s + 1, qc, B.beta, False); dh = kern(s + 1, s + 1, qc, B.beta, True)
    grad = [wsum(vdn(-s * dh), vup(-s * dl), 2.0 * B.A[:, a]) for a in range(5)]
    return val, grad

def sums_box(s, B):
    """enclosures over the box of P_s, grad, Hessian (real-space part only)."""
    w = np.full(B.ql.shape, 2.0)
    vl = kern(s, s, B.qh, B.beta, False); vh = kern(s, s, B.ql, B.beta, True)
    val = wsum(vl, vh, w)
    # phi' in [-s*k1(ql), -s*k1(qh)]
    k1h = kern(s + 1, s + 1, B.ql, B.beta, True); k1l = kern(s + 1, s + 1, B.qh, B.beta, False)
    grad = [wsum(vdn(-s * k1h), vup(-s * k1l), 2.0 * B.A[:, a]) for a in range(5)]
    k2h = kern(s + 2, s + 2, B.ql, B.beta, True); k2l = kern(s + 2, s + 2, B.qh, B.beta, False)
    ss1 = float(s * (s + 1))
    H = [[None] * 5 for _ in range(5)]
    for a in range(5):
        for bb in range(a, 5):
            H[a][bb] = H[bb][a] = wsum(vdn(ss1 * k2l), vup(ss1 * k2h), 2.0 * B.A[:, a] * B.A[:, bb])
    return val, grad, H

def full_P(s, B, xc):
    """P_s = realsum + C_s D^-1/2 - c_s : centre value/gradient and box value/grad/Hessian."""
    Cs, cs, _ = const_terms(s, B.sig)
    Xc = [I(v) for v in xc]
    Dc, gDc, HDc = det_parts(*Xc)
    rc, grc, _ = dinvsqrt(Dc, gDc, HDc)
    vC, gC = sums_center(s, B, xc)
    Pc = vC + Cs * rc - cs
    gPc = [gC[a] + Cs * grc[a] for a in range(5)]
    rB, grB, HrB = dinvsqrt(B.D, B.gD, B.HD)
    vB, gB, HB = sums_box(s, B)
    PB = vB + Cs * rB - cs
    gPB = [gB[a] + Cs * grB[a] for a in range(5)]
    HPB = [[HB[a][bb] + Cs * HrB[a][bb] for bb in range(5)] for a in range(5)]
    return Pc, gPc, PB, gPB, HPB, rB

def ratio_derivs(u, gu, Hu, v, gv, Hv):
    """F = u^2/v : value, gradient, Hessian (intervals)."""
    vi = v.inv(); vi2 = vi * vi; vi3 = vi2 * vi
    F = u * u * vi
    g = [I(2.0) * u * gu[a] * vi - u * u * gv[a] * vi2 for a in range(5)]
    if Hu is None: return F, g, None
    H = [[None] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(a, 5):
            h = (I(2.0) * (gu[a] * gu[b] + u * Hu[a][b]) * vi
                 - I(2.0) * u * (gu[a] * gv[b] + gu[b] * gv[a]) * vi2
                 - u * u * Hv[a][b] * vi2 + I(2.0) * u * u * gv[a] * gv[b] * vi3)
            H[a][b] = H[b][a] = h
    return F, g, H

# ---------------------------------------------------------------- quadratic-model bound
def quad_bound(gm, A, h):
    """rigorous upper bound of max_{|delta_a| <= h_a} gm.delta + 1/2 delta^T A delta (gm, A, h floats exact)."""
    n = len(h)
    if max(h) == 0: return 0.0
    # simple bound
    s1 = I(0.0)
    for a in range(n):
        s1 = s1 + I(abs(gm[a])) * I(h[a])
        s1 = s1 + I(0.5) * I(max(A[a][a], 0.0)) * I(h[a]) * I(h[a])
        for b in range(n):
            if b != a: s1 = s1 + I(0.5) * I(abs(A[a][b])) * I(h[a]) * I(h[b])
    best = s1.hi
    # dual bound: approximate box maximiser by projected gradient ascent
    An = np.array(A); g = np.array(gm); hv = np.array(h)
    L = max(np.abs(np.linalg.eigvalsh(An)).max(), 1e-12)
    dl = np.zeros(n)
    for _ in range(300):
        dl = np.clip(dl + (g + An @ dl) / L, -hv, hv)
    grad = g + An @ dl
    nu = np.where(np.abs(dl) >= hv * (1 - 1e-9), np.maximum(grad * dl / np.maximum(2 * hv * hv, 1e-300), 0.0), 0.0)
    for extra in (0.0, 1e-6, 1e-3, 1e-1, 1.0, 10.0):
        nuv = nu + extra * (np.abs(An).max() + 1e-9)
        Bm = 2 * np.diag(nuv) - An
        ev = np.linalg.eigvalsh(Bm)
        if ev[0] <= 0:
            nuv = nuv + (-ev[0] * 0.5 + 1e-9 * (1 + abs(ev[0])))
            Bm = 2 * np.diag(nuv) - An
            ev = np.linalg.eigvalsh(Bm)
            if ev[0] <= 0: continue
        BI = [[(I(2.0) * I(float(nuv[a])) if a == b else I(0.0)) - I(A[a][b]) for b in range(n)] for a in range(n)]
        tau = ev[0] * 0.9
        if not chol_pd([[BI[a][b] - (tau if a == b else 0.0) for b in range(n)] for a in range(n)]):
            continue
        v = np.linalg.solve(Bm, g)
        vI = [I(float(t)) for t in v]
        r = [I(float(g[a])) - sum((BI[a][b] * vI[b] for b in range(n)), I(0.0)) for a in range(n)]
        vBv = sum((vI[a] * BI[a][b] * vI[b] for a in range(n) for b in range(n)), I(0.0))
        vr = sum((vI[a] * r[a] for a in range(n)), I(0.0))
        rr = sum((r[a].sq() for a in range(n)), I(0.0))
        quad = I(0.5) * (vBv + I(2.0) * vr + rr / I(tau))
        tot = quad + sum((I(float(nuv[a])) * I(h[a]) * I(h[a]) for a in range(n)), I(0.0))
        best = min(best, tot.hi)
        break
    return best

# ---------------------------------------------------------------- box test
def box_upper(lo, hi):
    """rigorous upper bound of R over the box (or None if the box needs splitting first),
    and a suggested split coordinate."""
    B = prepare(lo, hi)
    if B is None: return None, int(np.argmax(np.array(hi) - np.array(lo)))
    xc = (np.asarray(lo, float) + np.asarray(hi, float)) / 2
    h = list((np.asarray(hi, float) - np.asarray(lo, float)) / 2)
    Dlo_is = I(B.D.lo).sqrt().inv()
    E3 = remainder_value(3, B, Dlo_is)
    P3c, g3c, P3B, g3B, H3B, _ = full_P(3, B, xc)
    P6c, g6c, P6B, g6B, H6B, _ = full_P(6, B, xc)
    if P6c.lo <= 0 or P6B.lo <= 0: return None, int(np.argmax(h))
    u_c = P3c + I(0.0, E3); u_B = P3B + I(0.0, E3)
    Fc, gc, _ = ratio_derivs(u_c, g3c, None, P6c, g6c, None)
    _, _, HB = ratio_derivs(u_B, g3B, H3B, P6B, g6B, H6B)
    gm = [gc[a].mid() for a in range(5)]
    grad_rad = sum((I(max(gc[a].hi - gm[a], gm[a] - gc[a].lo)) * I(h[a]) for a in range(5)), I(0.0))
    Hm = [[HB[a][b].mid() for b in range(5)] for a in range(5)]
    rad = math.sqrt(sum(max(HB[a][b].hi - Hm[a][b], Hm[a][b] - HB[a][b].lo) ** 2 for a in range(5) for b in range(5)))
    rad = upf(rad * (1 + 1e-12))
    A = [[(upf(Hm[a][b] + rad) if a == b else Hm[a][b]) for b in range(5)] for a in range(5)]
    q = quad_bound(gm, A, h)
    U = (I(Fc.hi) + grad_rad + I(q)).hi
    # split heuristic: coordinate with largest contribution
    contrib = [abs(gm[a]) * h[a] + sum(abs(A[a][b]) * h[a] * h[b] for b in range(5)) for a in range(5)]
    return U, int(np.argmax(contrib))

# ---------------------------------------------------------------- domain
REPS = [(1, 1, .5, .5, .5), (1, 1, 0, .5, .5), (1, 1, -.5, 0, .5), (1, 1, -.5, .5, 0), (1, 1, .5, 0, .5), (1, 1, .5, .5, 0)]
H0 = 1.0 / 64

def infeasible(lo, hi):
    b0, c0, d0, e0, f0 = lo; b1, c1, d1, e1, f1 = hi
    if c1 < b0: return True                       # c >= b
    if b0 >= 4 or c0 >= 6.25: return True         # excluded by 4d1d (P3)
    if d0 > b1 / 2 or d1 < -b1 / 2: return True   # |d| <= b/2
    for s1 in (1, -1):
        for s2 in (1, -1):
            # max over box of 1 + b + 2(s1 e + s2 d + s1 s2 f)
            m = 1 + b1 + 2 * ((e1 if s1 > 0 else -e0) + (d1 if s2 > 0 else -d0) + (f1 if s1 * s2 > 0 else -f0))
            if m < 0: return True
    return False

GRID = 2.0 ** 20
def contract(lo, hi):
    """shrink the box to a box containing (box intersect C) by propagating the linear constraints of C;
    bounds are rounded outward to the grid 2^-20 so that q_n stays exactly representable.  None if empty."""
    lo = list(lo); hi = list(hi)
    hi[0] = min(hi[0], 4.0); hi[1] = min(hi[1], 6.25)    # b <= 4, c <= 6.25: the rest is excluded by 4d1d (P3)
    for _ in range(4):
        lo[1] = max(lo[1], lo[0]); hi[0] = min(hi[0], hi[1])                  # c >= b
        hi[2] = min(hi[2], hi[0] / 2); lo[2] = max(lo[2], -hi[0] / 2)        # |d| <= b/2
        lo[0] = max(lo[0], 2 * lo[2], -2 * hi[2])
        for s1 in (1, -1):
            for s2 in (1, -1):
                co = {0: 1.0, 2: 2.0 * s2, 3: 2.0 * s1, 4: 2.0 * s1 * s2}   # 1 + sum co_v x_v >= 0
                mx = {v: (a * hi[v] if a > 0 else a * lo[v]) for v, a in co.items()}
                for v, a in co.items():
                    rest = 1.0 + sum(mx[w] for w in co if w != v)            # a x_v >= -rest
                    bnd = -rest / a
                    if a > 0: lo[v] = max(lo[v], math.floor(bnd * GRID) / GRID)
                    else: hi[v] = min(hi[v], math.ceil(bnd * GRID) / GRID)
        lo = [math.floor(v * GRID) / GRID for v in lo]; hi = [math.ceil(v * GRID) / GRID for v in hi]
        if any(lo[i] > hi[i] for i in range(5)): return None
    return tuple(lo), tuple(hi)

def in_concave_box(lo, hi):
    for r in REPS:
        if all(r[i] - H0 <= lo[i] and hi[i] <= r[i] + H0 for i in range(5)):
            return True
    return False

def roots():
    out = []
    for b0 in (1, 2, 3):
        for c0 in range(b0, 7):
            for d0 in (-2, -1, 0, 1):
                lo = [b0, c0, d0, 0.0, 0.0]; hi = [b0 + 1, c0 + 1, d0 + 1, 0.5, 0.5]
                if not infeasible(lo, hi): out.append((tuple(map(float, lo)), tuple(map(float, hi))))
    return out

# ---------------------------------------------------------------- remainder with derivatives (for the concavity test)
def remainder_full(s, B):
    """enclosures of T_s = (real tail outside B's point set) + (reciprocal part) on the box:
    value in [0, v], |d_a T| <= g1, |d_a d_b T| <= g2 (uniform in a, b).
    real:  |A_a| <= |n|^2 <= q/lam,  phi' = -s q^-(s+1) Q_{s+1},  phi'' = s(s+1) q^-(s+2) Q_{s+2}.
    recip: T = pi^s/Gamma(s) D^-1/2 W,  W = sum_k R_s(K_k),  |R_s^(j)(K)| <= pi^j alpha^(s-3/2-j) e^(-pi K/alpha),
           |dK| <= K/lam, |d2K| <= 2K/lam^2 (|dG/dx_a|_2 = 1)."""
    lam = I(B.lam)
    v_re = tail_real(s, s, B.r2, B.beta, B.delta2)
    g_re = (I(float(s)) / lam * I(tail_real(s, s + 1, B.r2, B.beta, B.delta2))).hi
    h_re = (I(float(s * (s + 1))) / (lam * lam) * I(tail_real(s, s + 2, B.r2, B.beta, B.delta2))).hi
    gam = PI / B.alpha
    S0, S1, S2 = (I(0.0, recip_sum(j, gam, B.kap2)) for j in (0, 1, 2))
    sg = B.sig
    def apow(k2):            # alpha^(k2/2) = sigma^k2, k2 may be negative
        p = I(1.0)
        for _ in range(abs(k2)): p = p * sg
        return p if k2 >= 0 else p.inv()
    W0 = apow(2 * s - 3) * S0
    W1 = PI * apow(2 * s - 5) * S1 / lam
    W2 = PI * PI * apow(2 * s - 7) * S2 / (lam * lam) + I(2.0) * PI * apow(2 * s - 5) * S1 / (lam * lam)
    pis = I(1.0)
    for _ in range(s): pis = pis * PI
    cpre = pis / I(gamma_int(s))
    r, gr, Hr = dinvsqrt(B.D, B.gD, B.HD)
    v_rc = (cpre * r * W0).hi
    g_rc = max((cpre * (I(gr[a].mag()) * W0 + r * W1)).hi for a in range(5))
    h_rc = max((cpre * (I(Hr[a][b].mag()) * W0 + I(2.0 * gr[a].mag()) * W1 + r * W2)).hi
               for a in range(5) for b in range(5))
    return upf(v_re + v_rc), upf(g_re + g_rc), upf(h_re + h_rc)

def concave_box(lo, hi):
    """True if the Hessian of R is certified negative definite on the whole box."""
    B = prepare(lo, hi)
    if B is None: return False
    out = []
    for s in (3, 6):
        Cs, cs, _ = const_terms(s, B.sig)
        rB, grB, HrB = dinvsqrt(B.D, B.gD, B.HD)
        vB, gB, HB = sums_box(s, B)
        v, g1, g2 = remainder_full(s, B)
        P = vB + Cs * rB - cs + I(0.0, v)
        gP = [gB[a] + Cs * grB[a] + I(-g1, g1) for a in range(5)]
        HP = [[HB[a][b] + Cs * HrB[a][b] + I(-g2, g2) for b in range(5)] for a in range(5)]
        out.append((P, gP, HP))
    (u, gu, Hu), (w, gw, Hw) = out
    if u.lo <= 0 or w.lo <= 0: return False
    _, _, H = ratio_derivs(u, gu, Hu, w, gw, Hw)
    return chol_pd([[-H[a][b] for b in range(5)] for a in range(5)])

def concave_cover(rep, h0, maxdepth=12):
    """split [rep-h0, rep+h0] until every piece passes concave_box; returns (#pieces, ok)."""
    stack = [(tuple(r - h0 for r in rep), tuple(r + h0 for r in rep), 0)]
    n = 0
    while stack:
        lo, hi, dep = stack.pop()
        if concave_box(lo, hi):
            n += 1; continue
        if dep >= maxdepth: return n, False
        k = int(np.argmax(np.array(hi) - np.array(lo)))
        m = (lo[k] + hi[k]) / 2
        hi1 = list(hi); hi1[k] = m; lo2 = list(lo); lo2[k] = m
        stack.append((lo, tuple(hi1), dep + 1)); stack.append((tuple(lo2), hi, dep + 1))
    return n, True

# ---------------------------------------------------------------- branch and bound driver
RF_LO = 17.2204003134075626      # R(FCC) = 17.22040031340756262761728(+-2e-24), 4d1d (P1); NOTE this float is ~1e-16 ABOVE it, so claims use only boxes with U well below R(F)
MINW = 2.0 ** -14

def vol(lo, hi): return float(np.prod(np.array(hi) - np.array(lo)))

def bnb_box(args):
    lo0, hi0 = args
    stack = [(lo0, hi0)]
    st = dict(done=0, pruned=0, concave=0, fail=[], worst=-INF, vdone=0.0, vfail=0.0, vexcl=0.0, t=0.0)
    t0 = time.time()
    while stack:
        lo, hi = stack.pop()
        if infeasible(lo, hi): st["pruned"] += 1; continue
        cb = contract(lo, hi)
        if cb is None: st["pruned"] += 1; continue
        lo, hi = cb
        if in_concave_box(lo, hi): st["concave"] += 1; st["vexcl"] += vol(lo, hi); continue
        U, k = box_upper(lo, hi)
        if U is not None and U < RF_LO:
            st["done"] += 1; st["worst"] = max(st["worst"], U); st["vdone"] += vol(lo, hi); continue
        if hi[k] - lo[k] <= MINW:
            st["fail"].append((lo, hi, U)); st["vfail"] += vol(lo, hi); continue
        m = (lo[k] + hi[k]) / 2
        hi1 = list(hi); hi1[k] = m; lo2 = list(lo); lo2[k] = m
        stack.append((lo, tuple(hi1))); stack.append((tuple(lo2), hi))
    st["t"] = time.time() - t0
    return lo0, hi0, st

def split_all(boxes, times):
    for _ in range(times):
        nb = []
        for lo, hi in boxes:
            k = int(np.argmax(np.array(hi) - np.array(lo)))
            m = (lo[k] + hi[k]) / 2
            hi1 = list(hi); hi1[k] = m; lo2 = list(lo); lo2[k] = m
            nb += [(lo, tuple(hi1)), (tuple(lo2), hi)]
        boxes = [b for b in nb if not infeasible(*b)]
    return boxes

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "selftest":
        x0 = (1.0, 1.0, 0.5, 0.5, 0.5)
        for h in (0.0, 2.0 ** -12, 2.0 ** -8):
            lo = tuple(v - h for v in x0); hi = tuple(v + h for v in x0)
            t = time.time(); U, k = box_upper(lo, hi)
            print("box h=%g  U=%r  (R(F)=17.220400313407563)  %.3fs" % (h, U, time.time() - t))
        for x in [(1.2, 1.5, 0.1, 0.2, 0.3), (2.5, 5.0, -0.9, 0.4, 0.1)]:
            print(x, box_upper(x, x))
        B = prepare(x0, x0)
        for s in (3, 6): print("remainder", s, remainder_full(s, B))
    elif mode == "concave":
        h0 = H0
        for r in REPS:
            t = time.time(); n, ok = concave_cover(r, h0)
            print("rep", r, "h0", h0, "pieces", n, "ok", ok, "%.1fs" % (time.time() - t)); sys.stdout.flush()
    elif mode == "tinyconcave":
        for k in (11, 12, 13, 14, 15, 16):
            res = [concave_box(tuple(v - 2.0 ** -k for v in r), tuple(v + 2.0 ** -k for v in r)) for r in REPS]
            print("half-width 2^-%d" % k, res); sys.stdout.flush()
    elif mode == "bnb":
        from multiprocessing import Pool
        nsplit = int(sys.argv[2]); nproc = int(sys.argv[3])
        H0 = float(Fr(sys.argv[4])); MINW = float(Fr(sys.argv[5]))
        CMIN = float(Fr(sys.argv[8])) if len(sys.argv) > 8 else 0.0
        print("excluded half-width", H0, "min width", MINW, "c >=", CMIN)
        rts = []
        for lo, hi in roots():                      # restrict to c >= CMIN (c = lambda_3^2)
            lo = list(lo); lo[1] = max(lo[1], CMIN)
            if lo[1] < hi[1] and not infeasible(lo, hi): rts.append((tuple(lo), hi))
        boxes = split_all(rts, nsplit)
        print("roots", len(rts), "work boxes", len(boxes)); sys.stdout.flush()
        if len(sys.argv) > 6: boxes = boxes[int(sys.argv[6])::int(sys.argv[7])]
        tot = dict(done=0, pruned=0, concave=0, fail=0, vdone=0.0, vfail=0.0, vexcl=0.0); worst = -INF; t0 = time.time()
        fails = []
        with Pool(nproc) as p:
            for i, (lo, hi, st) in enumerate(p.imap_unordered(bnb_box, boxes, chunksize=1)):
                for k in ("done", "pruned", "concave", "vdone", "vfail", "vexcl"): tot[k] += st[k]
                tot["fail"] += len(st["fail"]); fails += st["fail"][:5]
                worst = max(worst, st["worst"])
                if True:
                    print(i, len(boxes), lo, hi, "box %.0fs" % st["t"], tot, "worst U %.9f" % worst, "%.0fs" % (time.time() - t0)); sys.stdout.flush()
        print("FINAL", tot, "worst certified U %.12f" % worst, "R_F_lo", RF_LO, "%.0fs" % (time.time() - t0))
        for f in fails[:50]: print("FAIL", f)
