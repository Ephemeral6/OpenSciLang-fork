"""Wide-plane variant (record 20261230-133146-gavinnull-94bf of the crystals topic) of
cover6_n3.py (record 20261230-115458-gavinnull-2f9c), itself cover6.py of record
20261230-033736-gavinnull-0d11 with the local threshold LOCAL_THR (default 8.63).
Changes in this file, nothing else:
  * the initial box is the environment variable BOX = 'lo1,..,lo6:hi1,..,hi6'
    (default: 0d11's box [0.71875,2]^2 x [0.71875,4] x [0.71875,6]^3);
    for b in [2,3] use BOX=0.71875,2,2,0.71875,0.71875,0.71875:3,3,6,8,8,8;
  * if UNIF_THR is set, every box (local or not, any h) gets that one threshold;
  * bfs prints the largest bound among all score-excluded boxes.
d,e,f <= 1.35^2 + c <= 1.8225 + 6 < 8, so the box with hi = (3,3,6,8,8,8) contains every
realizable point with a <= b <= 3 (c <= a+b <= 6); b >= 2 is imposed by lo.

Independent branch-and-bound check of the three single-step bounds of the
'Six-coordinate interval cover' in X. Bai's two-atom-cell proof (PC #6779,
wwwbxy123/physics-commons-solutions f1cbecf, pc-90740/PROOF.md):

  1. B(p,h) < 8.65  everywhere;
  2. B(p,h) < 8.611 unless the step is local;
  3. B(p,h) < 8.571 if h not in [0.62, 0.90];

on 0.54 <= h <= 1.35, reduced plane a <= b <= c <= a+b, b <= 2, p in the closed
triangle 0,u,v, all squared distances in the plane and across the step >= 0.72.
B = P0 + P1(p,h) + S+(2h) + sum_{n>=3} S(nh)  (score units, w(x) = 2x^-3 - x^-6).

Written from the mathematical statement only; the author's verify.py was not read
or run.  Coordinates X = (a,b,c,d,e,f) as in PROOF.md (all near squared distances
are integer linear forms in X).  The upper bound on a box is a centred second-order
form (see the record for the derivation):
  near terms   : w(y) <= w(y0) + w'(y0)(y-y0) + M/2 (y-y0)^2,  M >= sup (w'')^+ ,
                 or a crude monotone bound sup w on the range if the range reaches 0.5;
  lattice tails: w <= 2y^-3 with |xu+yv|^2 >= (3a/4) max(|x|,|y|)^2;
  far planes   : Poisson bound S(L) <= pi/(A L^4) (1 + 8F(x)/(1-6e^-x)), AM-GM split of
                 D^-1/2 z^-2, chord bounds of the convex decreasing D^-1, z^-4, and the
                 exact identity z = L_y(X) - (x-Gy)^T G^-1 (x-Gy), x-Gy = (x0-G0 y) + eta;
  S+ correction: S+ <= S - sum_{|i|,|j|<=1} R(x) x^-6 with R increasing, tangent of -C x^-6.
All arithmetic is binary64 with one-ulp outward steps (nextafter) after every
operation; long dot products/sums carry the a-priori bound GAM * sum|terms|.

Usage:  python cover6.py control
        python cover6.py run NPROC [SPLITLEVEL]
"""
import os, sys, time, math
import numpy as np

INF = np.inf
GAM = 1e-12          # >= 2 * gamma_n for every sum/dot of n <= 2000 binary64 terms
NIDX = 10            # retained lattice indices |i|,|j| <= NIDX


def up(x):
    return np.nextafter(x, INF)


def dn(x):
    return np.nextafter(x, -INF)


# ---------- interval helpers: an interval is a pair (lo, hi) of arrays ----------
def iadd(a, b):
    return dn(a[0] + b[0]), up(a[1] + b[1])


def isub(a, b):
    return dn(a[0] - b[1]), up(a[1] - b[0])


def imul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return dn(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))), \
        up(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3])))


def iscal(c, a):            # c: exact float (array) times interval a
    lo, hi = c * a[0], c * a[1]
    return dn(np.minimum(lo, hi)), up(np.maximum(lo, hi))


def pinv(a):                # 1/a for a > 0
    return dn(1.0 / a[1]), up(1.0 / a[0])


def pmul(a, b):             # both nonnegative
    return dn(a[0] * b[0]), up(a[1] * b[1])


def pt(x):
    return (x, x)


def pows(y):                # y > 0 interval -> dict of y^-k
    i1 = pinv(y)
    i2 = pmul(i1, i1)
    i3 = pmul(i2, i1)
    i4 = pmul(i2, i2)
    i5 = pmul(i4, i1)
    i6 = pmul(i3, i3)
    i7 = pmul(i6, i1)
    i8 = pmul(i4, i4)
    return {1: i1, 3: i3, 4: i4, 5: i5, 6: i6, 7: i7, 8: i8}


def w_iv(y):
    p = pows(y)
    return isub(iscal(2.0, p[3]), p[6])


def w_and_w1(y):
    p = pows(y)
    return isub(iscal(2.0, p[3]), p[6]), isub(iscal(6.0, p[7]), iscal(6.0, p[4]))


def sum_up(A, axis=-1):     # rigorous upper bound of an exact sum of the float entries
    s = A.sum(axis=axis)
    e = np.abs(A).sum(axis=axis)
    return up(s + up(GAM * up(e)))


def sum_dn(A, axis=-1):
    s = A.sum(axis=axis)
    e = np.abs(A).sum(axis=axis)
    return dn(s - up(GAM * up(e)))


PI_LO = math.pi                    # float(pi) < pi
PI_UP = up(np.float64(math.pi))
SQ_PI8_UP = up(np.float64(math.sqrt(math.pi / 8)) * (1 + 1e-15))
Z3_UP = 0.0198232338               # > pi^4/90 - 1 - 1/16 = 0.019823233711...


def expneg_up(x):                  # upper bound of exp(-x), x > 0: (1+x/2^16)^(-2^16)
    u = dn(1.0 + x / 65536.0)
    for _ in range(16):
        u = dn(u * u)
    return up(1.0 / u)


# ---------- R(x) lower-bound table (exact Arb enclosures, rounded down) ----------
RT_STEP = 64
RT_MAX = 16.0
_RT = None


def rtable():
    global _RT
    if _RT is None:
        import flint
        flint.ctx.prec = 200
        T = flint.arb(120) ** (flint.arb(1) / 3)
        vals = []
        i = 0
        while True:
            x = flint.arb(1) + flint.arb(i) / RT_STEP
            if x > RT_MAX:
                break
            tx = T * x
            ex = (-tx).exp()
            R = 1 + ex * (2 * x ** 3 * (1 + tx + tx ** 2 / 2)
                          - (1 + tx + tx ** 2 / 2 + tx ** 3 / 6 + tx ** 4 / 24 + tx ** 5 / 120))
            v = float(R.lower())               # arb lower endpoint, then float rounding
            vals.append(dn(np.float64(v)))     # step down once more: float(.) may round up
            i += 1
        _RT = np.array(vals)
    return _RT


def r_lo(x):                       # lower bound of R(x), x >= 1 (R increasing)
    t = rtable()
    idx = np.floor((np.maximum(x, 1.0) - 1.0) * RT_STEP).astype(np.int64)
    idx = np.clip(idx, 0, len(t) - 1)
    return np.where(x >= 1.0, t[idx], 0.0)


# ---------- linear forms ----------
def build_terms(N=NIDX):
    rows = []
    for i in range(-N, N + 1):          # P0: one of each opposite pair
        for j in range(-N, N + 1):
            if (i, j) == (0, 0) or not (i > 0 or (i == 0 and j > 0)):
                continue
            rows.append((i * (i + j), j * (i + j), -i * j, 0, 0, 0))
    n0 = len(rows)
    for i in range(-N, N + 1):          # P1: all indices
        for j in range(-N, N + 1):
            rows.append((i * (i + j) - i, j * (i + j) - j, -i * j, 1 - i - j, i, j))
    return np.array(rows, dtype=np.float64), n0


CT, N0 = build_terms()
CTP = np.maximum(CT, 0.0)
CTN = np.minimum(CT, 0.0)
CTA = np.abs(CT)
GROW = np.array([1, 1, -1, -1, 1, 1], dtype=np.float64)       # g = a+b-c-d+e+f
CORR = [  # (|y|^2 coefficients on (a,b,c), multiplicity): y in {0, +-u, +-v, +-(u-v), +-(u+v)}
    ((0, 0, 0), 1.0), ((1, 0, 0), 2.0), ((0, 1, 0), 2.0), ((0, 0, 1), 2.0), ((2, 2, -1), 2.0)]

LOC_LO = up(np.float64(0.855))     # strictly above 0.855
LOC_HI = dn(np.float64(1.032))     # strictly below 1.032
LTHR = float(os.environ.get('LOCAL_THR', '8.63'))   # N=3 version: local in-range threshold (0d11 used 8.65)
T1, T2, T3 = dn(np.float64(LTHR)), dn(np.float64(8.611)), dn(np.float64(8.571))
if os.environ.get('NEGATIVE_CONTROL'):     # false claim 'B < 8.611 everywhere' (B at relaxed HCP is 8.61122)
    T1 = T2
UTHR = os.environ.get('UNIF_THR')
if UTHR is not None:                        # one threshold for every box
    UTHR = float(UTHR)
    LTHR = UTHR
    T1 = T2 = T3 = dn(np.float64(UTHR))
C072 = dn(np.float64(0.72))
C2916 = dn(np.float64(0.2916))
C18225 = up(np.float64(1.8225))


def tail_up(alo):
    q = dn(0.75 * alo)
    q3 = up(1.0 / dn(dn(q * q) * q))
    N = NIDX
    t0 = 8.0 / (4.0 * (N + 0.5) ** 4)
    t1 = 16.0 * (1.0 / (4.0 * (N - 0.5) ** 4) + 1.0 / (5.0 * (N - 0.5) ** 5))
    return up(up(q3 * up(t0 * (1 + 1e-15))) + up(q3 * up(t1 * (1 + 1e-15))))


DEBUG = {}


def evaluate(lo, hi):
    """lo, hi: (n,6) dyadic box endpoints.  Returns (status, ub, thr, G, r)
    status: 0 = needs split, 1 = excluded by score, 2 = geometrically empty."""
    n = lo.shape[0]
    X0 = (lo + hi) * 0.5                      # exact (dyadic)
    r = (hi - lo) * 0.5                       # exact
    al, bl, cl, dl, el, fl = lo.T
    ah, bh, ch, dh, eh, fh = hi.T
    ra, rb, rc, rd, re_, rf = r.T
    a0, b0, c0, d0, e0, f0 = X0.T
    empty = np.zeros(n, bool)
    # ordering / triangle-inequality emptiness (exact or outward-rounded comparisons)
    empty |= al > bh
    empty |= bl > ch
    empty |= cl > up(ah + bh)
    empty |= dn(dl - eh) > ah
    empty |= dn(el - dh) > ah
    empty |= dn(dl - fh) > bh
    empty |= dn(fl - dh) > bh
    empty |= dn(el - fh) > ch
    empty |= dn(fl - eh) > ch
    # g = e+f-d+a+b-c >= 0.72
    gl = dn(dn(dn(dn(dn(el + fl) - dh) + al) + bl) - ch)
    gh = up(up(up(up(up(eh + fh) - dl) + ah) + bh) - cl)
    empty |= gh < C072
    # --- Gram data ---
    A_ = (al, ah); B_ = (bl, bh); C_ = (cl, ch)
    M_ = iscal(0.5, isub(iadd(A_, B_), C_))
    Mabs = np.maximum(np.abs(M_[0]), np.abs(M_[1]))
    m0 = iscal(0.5, isub(iadd(pt(a0), pt(b0)), pt(c0)))
    D0 = isub(imul(pt(a0), pt(b0)), imul(m0, m0))
    J = (isub(pt(b0), m0), isub(pt(a0), m0), m0)
    Jabs = [np.maximum(np.abs(j[0]), np.abs(j[1])) for j in J]
    lin = up(up(up(Jabs[0] * ra) + up(Jabs[1] * rb)) + up(Jabs[2] * rc))
    qD = up(up(ra * rb) + up(0.25 * up(up(ra + rb) + rc) ** 2))
    Dlo_t = dn(dn(D0[0] - lin) - qD)
    Dlo = np.maximum(Dlo_t, dn(0.75 * dn(al * bl)))
    Dhi = up(up(D0[1] + lin) + up(ra * rb))
    # p in triangle: s = (b x1 - m x2)/D >= 0, t = (a x2 - m x1)/D >= 0, s+t <= 1
    X1 = iscal(0.5, isub(iadd(A_, (dl, dh)), (el, eh)))
    X2 = iscal(0.5, isub(iadd(B_, (dl, dh)), (fl, fh)))
    sn = isub(imul(B_, X1), imul(M_, X2))
    tn = isub(imul(A_, X2), imul(M_, X1))
    stn = iadd(imul(isub(B_, M_), X1), imul(isub(A_, M_), X2))
    empty |= sn[1] < 0
    empty |= tn[1] < 0
    empty |= stn[0] > Dhi
    # --- height: z = L_y(X) - eta^T G^-1 eta ---
    mm = 0.5 * (a0 + b0 - c0)
    det = a0 * b0 - mm * mm
    x1 = 0.5 * (a0 + d0 - e0)
    x2 = 0.5 * (b0 + d0 - f0)
    s0 = np.clip((b0 * x1 - mm * x2) / det, -1.0, 2.0)
    t0 = np.clip((a0 * x2 - mm * x1) / det, -1.0, 2.0)
    s0 = np.round(s0 * 2.0 ** 20) / 2.0 ** 20
    t0 = np.round(t0 * 2.0 ** 20) / 2.0 ** 20
    q0 = 1.0 - s0 - t0                                     # exact
    kap = np.stack([-q0 * s0, -q0 * t0, -s0 * t0, q0, s0, t0], axis=1)   # exact products
    Lc = (np.zeros(n), np.zeros(n))
    for j in range(6):
        Lc = iadd(Lc, iscal(kap[:, j], pt(X0[:, j])))
    kr = sum_up(np.abs(kap) * r)
    Lmax = up(Lc[1] + kr)
    # x - G y = (x0 - G0 y) + eta; y is rounded/clipped, so the centre residual x0 - G0 y is kept
    xc1 = iscal(0.5, isub(iadd(pt(a0), pt(d0)), pt(e0)))
    xc2 = iscal(0.5, isub(iadd(pt(b0), pt(d0)), pt(f0)))
    res1 = isub(xc1, iadd(iscal(s0, pt(a0)), iscal(t0, m0)))
    res2 = isub(xc2, iadd(iscal(s0, m0), iscal(t0, pt(b0))))
    e1 = np.maximum(np.abs(res1[0]), np.abs(res1[1]))
    e2r = np.maximum(np.abs(res2[0]), np.abs(res2[1]))
    p1 = up(up(up(np.abs(0.5 - s0 - 0.5 * t0) * ra) + up(0.5 * np.abs(t0) * up(rb + rc))) + 0.5 * up(rd + re_))
    p2 = up(up(up(np.abs(0.5 - t0 - 0.5 * s0) * rb) + up(0.5 * np.abs(s0) * up(ra + rc))) + 0.5 * up(rd + rf))
    p1 = up(p1 + e1)
    p2 = up(p2 + e2r)
    qz = up(up(up(up(bh * up(p1 * p1)) + up(ah * up(p2 * p2))) + up(2.0 * up(Mabs * up(p1 * p2)))) / Dlo)
    zlo_raw = dn(dn(Lc[0] - kr) - qz)
    zhi = Lmax
    empty |= zhi < 0.29159999
    empty |= zlo_raw > C18225
    zlo = np.maximum(zlo_raw, C2916)
    zhi = np.maximum(zhi, zlo)
    # --- near terms ---
    Y0 = X0 @ CT.T                                         # (n, K)
    Ye = up(GAM * (np.abs(X0) @ CTA.T))
    Y0l, Y0h = dn(Y0 - Ye), up(Y0 + Ye)
    rho = up(r @ CTA.T)
    rho = up(rho + up(GAM * rho))
    ylo = dn(Y0l - rho)
    yhi = up(Y0h + rho)
    empty |= (yhi < C072).any(axis=1)
    tay = ylo >= 0.5
    yl_s = np.where(tay, Y0l, 1.0)
    yh_s = np.where(tay, Y0h, 1.0)
    W0, W1 = w_and_w1((yl_s, yh_s))
    # crude sup on [max(ylo,0.72), yhi]
    cl_ = np.maximum(ylo, C072)
    wl = w_iv((cl_, cl_))[1]
    wh = w_iv((np.maximum(yhi, C072), np.maximum(yhi, C072)))[1]
    crude = np.where(yhi <= 1.0, wh, np.where(cl_ >= 1.0, wl, 1.0))
    const_terms = np.where(tay, W0[1], crude)
    W1l = np.where(tay, W1[0], 0.0)
    W1h = np.where(tay, W1[1], 0.0)
    # sup (w'')^+ on [ylo, yhi] for Taylor terms
    xm = np.maximum(np.where(tay, ylo, 1.0), 1.205)
    pm = pows((xm, xm))
    ph = pows((np.where(tay, yhi, 1.0), np.where(tay, yhi, 1.0)))
    Mw = np.maximum(0.0, up(up(24.0 * pm[5][1]) - dn(42.0 * ph[8][0])))
    Mw = np.where(tay & (yhi > 1.205), Mw, 0.0)
    quad = up(0.5 * up(Mw * up(rho * rho)))
    Cnear = sum_up(const_terms)
    Qnear = sum_up(quad)
    Ghi = up(W1h @ CTP + W1l @ CTN)
    Ghi = up(Ghi + up(GAM * (np.abs(W1h) @ CTA + np.abs(W1l) @ CTA)))
    Glo = dn(W1l @ CTP + W1h @ CTN)
    Glo = dn(Glo - up(GAM * (np.abs(W1h) @ CTA + np.abs(W1l) @ CTA)))
    # --- far planes ---
    hlo = dn(np.sqrt(zlo))
    sbh = up(np.sqrt(bh))
    x2 = dn(dn(dn(4.0 * PI_LO) * hlo) / sbh)                   # 2 pi (2h) / sqrt(b), lower bound
    x3 = dn(1.5 * x2)

    def F_up(x):            # upper bound of F at the point x (F decreasing for x > 3/2)
        ex = expneg_up(x)
        ix = up(1.0 / x)
        poly = up(up(1.0 + up(1.875 * ix)) + up(0.8203125 * up(ix * ix)))
        x32 = up(up(np.sqrt(x)) * x)
        return up(up(SQ_PI8_UP * ex) * up(x32 * poly)), ex

    # dual lattice P*: |k|^2 = (b i^2 - 2 m i j + a j^2)/D for k = i u* + j v*;
    # |k| >= max(|i|,|j|)/sqrt(b).  Explicit for max(|i|,|j|) <= 2, shell bound beyond.
    def eps_up(L):          # upper bound of sum_{k != 0} f(2 pi L |k|), L = lower bound of height
        tot = np.zeros(n)
        for i in range(-2, 3):
            for j in range(-2, 3):
                if (i, j) == (0, 0):
                    continue
                nu = iadd(isub(iscal(float(i * i), B_), iscal(float(2 * i * j), M_)), iscal(float(j * j), A_))
                q = dn(nu[0] / Dhi)
                q = np.maximum(q, dn(max(i * i, j * j) / bh))
                xk = dn(dn(2.0 * PI_LO) * dn(L * dn(np.sqrt(q))))
                tot = up(tot + F_up(xk)[0])
        x1 = dn(dn(dn(2.0 * PI_LO) * L) / sbh)
        F3, _ = F_up(dn(3.0 * x1))
        ex1 = expneg_up(x1)
        return up(tot + up(up(24.0 * F3) / dn(1.0 - up(6.0 * ex1))))
    e2 = eps_up(dn(2.0 * hlo))
    e3 = eps_up(dn(3.0 * hlo))
    Kf = up(up(up(1.0 + e2) * 0.0625) + up(up(1.0 + e3) * Z3_UP))
    piK = up(PI_UP * Kf)
    z0 = np.clip(0.5 * (Lc[0] + Lc[1]), zlo, zhi)
    Dm = np.clip(0.5 * (D0[0] + D0[1]), Dlo, Dhi)
    lam = np.sqrt(Dm) / (z0 * z0)                              # any positive value
    cD = up(up(piK * lam) * 0.5)
    cZ = up(piK / dn(2.0 * lam))
    # chord of 1/D on [Dlo, Dhi], then D >= D0 + J.dX - qD
    sigD = -dn(1.0 / up(Dlo * Dhi))
    argD = dn(dn(D0[0] - qD) - Dlo)
    constD = iadd(pinv((Dlo, Dlo)), imul(pt(sigD), (argD, argD)))[1]
    gD = [imul(pt(sigD), J[k]) for k in range(3)]
    # chord of z^-4 on [zlo, zhi], then z >= Lc + kap.dX - qz
    zl2 = dn(zlo * zlo); zh2 = dn(zhi * zhi)
    num = dn(dn(zlo + zhi) * dn(zl2 + zh2))
    den4 = up(up(up(zlo * zlo) ** 2) * up(up(zhi * zhi) ** 2))
    sigZ = -dn(num / den4)
    argZ = dn(dn(Lc[0] - qz) - zlo)
    constZ = iadd(pows((zlo, zlo))[4], imul(pt(sigZ), (argZ, argZ)))[1]
    Cfar = up(up(cD * constD) + up(cZ * constZ))
    Gfl = np.zeros((n, 6)); Gfh = np.zeros((n, 6))
    for k in range(3):
        g = imul(pt(cD), gD[k])
        Gfl[:, k] += g[0]; Gfh[:, k] += g[1]
    for k in range(6):
        g = imul(pt(cZ), imul(pt(sigZ), pt(kap[:, k])))
        Gfl[:, k] = dn(Gfl[:, k] + g[0]); Gfh[:, k] = up(Gfh[:, k] + g[1])
    # S+ correction: -C x^-6 <= tangent at x0, with x <= 4 L_y(X) + |y|^2(X)
    Ccor = np.zeros(n)
    for (ca, cb, cc), mult in CORR:
        cvec = np.array([ca, cb, cc, 0, 0, 0], dtype=np.float64)
        ylo_ = dn(dn(ca * al + cb * bl) + (cc * ch if cc < 0 else cc * cl))
        xlo = dn(dn(4.0 * zlo) + ylo_)
        Cc = dn(mult * r_lo(xlo))
        Cc = np.maximum(Cc, 0.0)
        yc = (X0 @ cvec, X0 @ cvec)
        yc = (dn(yc[0]), up(yc[1]))
        x0 = np.maximum(4.0 * z0 + yc[0], xlo)
        xp = pows((x0, x0))
        arg = isub(iadd(iscal(4.0, Lc), yc), pt(x0))
        t1 = iscal(6.0 * Cc, xp[7])                           # 6 C x0^-7 (6*Cc may round: widen)
        t1 = (dn(t1[0] * (1 - 1e-15)), up(t1[1] * (1 + 1e-15)))
        val = iadd(iscal(-Cc, xp[6]), imul(t1, arg))
        Ccor = up(Ccor + val[1])
        coef = 4.0 * kap + cvec[None, :]                     # exact
        for k in range(6):
            g = imul(t1, pt(coef[:, k]))
            Gfl[:, k] = dn(Gfl[:, k] + g[0]); Gfh[:, k] = up(Gfh[:, k] + g[1])
    # --- total ---
    Gl = dn(Glo + Gfl); Gh = up(Ghi + Gfh)
    Gabs = np.maximum(np.abs(Gl), np.abs(Gh))
    Lin = sum_up(up(Gabs * r))
    ub = up(up(up(up(up(Cnear + Qnear) + Cfar) + Ccor) + Lin) + tail_up(al))
    # --- thresholds ---
    hin = (zlo_raw >= up(0.3844)) & (zhi <= dn(0.81))
    ch1 = (lo[:, :6] >= LOC_LO).all(axis=1) & (hi[:, :6] <= LOC_HI).all(axis=1)
    ch2 = (al >= LOC_LO) & (bl >= LOC_LO) & (dl >= LOC_LO) & (el >= LOC_LO) & (fl >= LOC_LO) & \
          (ah <= LOC_HI) & (bh <= LOC_HI) & (dh <= LOC_HI) & (eh <= LOC_HI) & (fh <= LOC_HI) & \
          (gl >= LOC_LO) & (gh <= LOC_HI)
    local = ch1 | ch2
    thr = np.where(hin, np.where(local, LTHR, 8.611), 8.571)
    if UTHR is not None:
        thr = np.full(n, UTHR)
    thr_safe = np.where(hin, np.where(local, T1, T2), T3)   # floats strictly below LTHR, 8.611, 8.571
    status = np.where(empty, 2, np.where(ub < thr_safe, 1, 0))
    if DEBUG.get('on'):
        DEBUG.update(Cnear=Cnear, Qnear=Qnear, Cfar=Cfar, Ccor=Ccor, Lin=Lin, zlo=zlo_raw, zhi=zhi, Dlo=Dlo, Dhi=Dhi, ncrude=(~tay).sum(axis=1), Gabs=Gabs, e2=e2)
    return status, ub, thr, Gabs, r


LO0 = np.array([0.71875] * 6)
HI0 = np.array([2.0, 2.0, 4.0, 6.0, 6.0, 6.0])
if os.environ.get('BOX'):
    _lo, _hi = os.environ['BOX'].split(':')
    LO0 = np.array([float(x) for x in _lo.split(',')])
    HI0 = np.array([float(x) for x in _hi.split(',')])
    assert LO0.shape == HI0.shape == (6,) and (LO0 < HI0).all()
WT = np.array([1.0, 1.0, 1.0 / 1.65, 1 / 1.2, 1 / 1.2, 1 / 1.2])


def split(lo, hi, Gabs, r):
    score = r * WT[None, :] if Gabs is None else r * WT[None, :] * (np.minimum(Gabs, 1e6) + 1.0)
    k = np.argmax(score, axis=1)
    mid = 0.5 * (lo[np.arange(len(k)), k] + hi[np.arange(len(k)), k])
    lo1, hi1 = lo.copy(), hi.copy()
    lo2, hi2 = lo.copy(), hi.copy()
    hi1[np.arange(len(k)), k] = mid
    lo2[np.arange(len(k)), k] = mid
    return np.concatenate([lo1, lo2]), np.concatenate([hi1, hi2])


def solve(args):
    lo, hi, depth0, maxnodes, batch = args
    stack = [(lo[None, :], hi[None, :], depth0)]
    stats = dict(nodes=0, excl=0, empty=0, maxdepth=0, minmargin={LTHR: 9.0, 8.611: 9.0, 8.571: 9.0})
    while stack:
        L, H, d = stack.pop()
        if len(L) > batch:
            stack.append((L[batch:], H[batch:], d))
            L, H = L[:batch], H[:batch]
        st, ub, thr, Gabs, r = evaluate(L, H)
        stats['nodes'] += len(L)
        stats['excl'] += int((st == 1).sum())
        stats['empty'] += int((st == 2).sum())
        stats['maxdepth'] = max(stats['maxdepth'], d)
        for T in (LTHR, 8.611, 8.571):
            sel = (st == 1) & (thr == T)
            if sel.any():
                stats['minmargin'][T] = min(stats['minmargin'][T], float((thr[sel] - ub[sel]).min()))
        need = st == 0
        if need.any():
            if d >= 90 or stats['nodes'] > maxnodes:
                stats['fail'] = (L[need][0].tolist(), H[need][0].tolist(), float(ub[need][0]), d)
                return stats
            L2, H2 = split(L[need], H[need], Gabs[need], r[need])
            stack.append((L2, H2, d + 1))
    return stats


def initial_boxes(level):
    L, H = LO0[None, :].copy(), HI0[None, :].copy()
    for _ in range(level):
        r = (H - L) * 0.5
        L, H = split(L, H, None, r)
    return L, H


def control():
    """Point evaluations of the bound (zero-width boxes) against direct float sums."""
    def point(a, b, c, s, t, h):
        m = 0.5 * (a + b - c); z = h * h
        sq = lambda x, y: a * x * x + b * y * y + 2 * m * x * y + z
        X = np.array([[a, b, c, sq(s, t), sq(s - 1, t), sq(s, t - 1)]])
        st, ub, thr, G, r = evaluate(X, X)
        return ub[0], X[0]

    def direct(a, b, c, s, t, h, N=80):
        m = 0.5 * (a + b - c)
        i, j = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing='ij')
        q = a * i * i + b * j * j + 2 * m * i * j
        w = lambda x: 2 * x ** -3 - x ** -6
        P0 = 0.5 * w(q[q > 0]).sum()
        qp = a * (s - i) ** 2 + b * (t - j) ** 2 + 2 * m * (s - i) * (t - j) + h * h
        P1 = w(qp).sum()
        T = 120 ** (1 / 3)
        x = q + 4 * h * h
        R = 1 + np.exp(-T * x) * (2 * x ** 3 * (1 + T * x + (T * x) ** 2 / 2)
                                  - sum((T * x) ** k / math.factorial(k) for k in range(6)))
        Sp = (2 * x ** -3 - R * x ** -6).sum()
        A = math.sqrt(a * b - m * m)
        far = 0.0
        for nn in range(3, 400):
            far += 2 * ((q + (nn * h) ** 2) ** -3).sum()
        far += math.pi / (A * h ** 4) * sum(1.0 / k ** 4 for k in range(400, 200000))
        # lattice-sum truncation at N=80: add integral tail estimate for P1 and planes (small)
        return P0 + P1 + Sp + far
    rows = []
    aH = 0.971273861 ** 2; hH = 0.971273861 * 1.632763 / 2
    rows.append(('relaxed HCP step', (aH, aH, aH, 1 / 3, 1 / 3, hH)))
    aF = 0.971233695 ** 2
    rows.append(('FCC square chart', (aF, aF, 2 * aF, 0.5, 0.5, math.sqrt(aF / 2))))
    rng = np.random.default_rng(1)
    k = 0
    while k < 6:
        a = rng.uniform(0.72, 1.6); b = rng.uniform(a, 2); c = rng.uniform(b, a + b)
        s, t = rng.random(2)
        if s + t > 1:
            continue
        h = rng.uniform(0.54, 1.35)
        m = 0.5 * (a + b - c)
        if min(a * x * x + b * y * y + 2 * m * x * y for x, y in ((s, t), (s - 1, t), (s, t - 1), (s - 1, t - 1))) + h * h < 0.72:
            continue
        rows.append((f'random {k}', (a, b, c, s, t, h))); k += 1
    for name, p in rows:
        ub, X = point(*p)
        B = direct(*p)
        print(f"{name:18s} X={np.round(X, 4).tolist()}  bound={ub:.6f}  direct B={B:.6f}  bound-B={ub - B:.2e}")
    # 300 further random feasible points, half of them near the HCP/FCC steps
    gaps = []
    while len(gaps) < 300:
        if len(gaps) % 2:
            a = rng.uniform(0.855, 1.05); b = rng.uniform(a, 1.1); c = rng.uniform(b, min(a + b, 2.0))
            s, t = rng.uniform(0, 0.6, 2); h = rng.uniform(0.6, 0.9)
        else:
            a = rng.uniform(0.72, 2); b = rng.uniform(a, 2); c = rng.uniform(b, a + b)
            s, t = rng.random(2); h = rng.uniform(0.54, 1.35)
        if s + t > 1:
            continue
        m = 0.5 * (a + b - c)
        if min(a * x * x + b * y * y + 2 * m * x * y for x, y in ((s, t), (s - 1, t), (s, t - 1), (s - 1, t - 1))) + h * h < 0.72:
            continue
        ub, X = point(a, b, c, s, t, h)
        gaps.append((ub - direct(a, b, c, s, t, h, N=60), ub))
    g = np.array(gaps)
    print(f"300 random feasible points: min(bound-B) = {g[:, 0].min():.3e}, max(bound-B) = {g[:, 0].max():.3e}, "
          f"median = {np.median(g[:, 0]):.3e}, largest bound = {g[:, 1].max():.6f}")


def work(args):
    L, H = args
    st, ub, thr, Gabs, r = evaluate(L, H)
    res = dict(nodes=len(L), excl=int((st == 1).sum()), empty=int((st == 2).sum()), minmargin={},
               maxub=float(ub[st == 1].max()) if (st == 1).any() else -9.0)
    for T in (LTHR, 8.611, 8.571):
        sel = (st == 1) & (thr == T)
        res['minmargin'][T] = float((thr[sel] - ub[sel]).min()) if sel.any() else 9.0
    need = st == 0
    if need.any():
        exc = ub[need] - thr[need]
        k = int(np.argmax(exc))
        res['worst'] = (float(exc[k]), L[need][k].tolist(), H[need][k].tolist())
        L2, H2 = split(L[need], H[need], Gabs[need], r[need])
    else:
        L2, H2 = np.zeros((0, 6)), np.zeros((0, 6))
    return res, L2, H2


def bfs(nproc, level, maxnodes, chunk=256, maxdepth=100):
    from multiprocessing import Pool
    t0 = time.time()
    L, H = initial_boxes(level)
    depth = level
    tot = dict(nodes=0, excl=0, empty=0)
    mm = {LTHR: 9.0, 8.611: 9.0, 8.571: 9.0}
    maxub = -9.0
    print("initial box lo", LO0.tolist(), "hi", HI0.tolist(),
          "UNIF_THR", UTHR, "LOCAL_THR", LTHR, flush=True)
    with Pool(nproc) as pool:
        while len(L):
            jobs = [(L[i:i + chunk], H[i:i + chunk]) for i in range(0, len(L), chunk)]
            out = pool.map(work, jobs, chunksize=max(1, len(jobs) // (8 * nproc)))
            worst = None
            for res, _, _ in out:
                for key in ('nodes', 'excl', 'empty'):
                    tot[key] += res[key]
                for T in mm:
                    mm[T] = min(mm[T], res['minmargin'][T])
                maxub = max(maxub, res['maxub'])
                if 'worst' in res and (worst is None or res['worst'][0] > worst[0]):
                    worst = res['worst']
            L = np.concatenate([o[1] for o in out]); H = np.concatenate([o[2] for o in out])
            msg = f"depth {depth}: frontier {len(L)}  nodes {tot['nodes']}  excl {tot['excl']}  empty {tot['empty']}  {time.time()-t0:.0f}s"
            if worst is not None:
                msg += f"  worst ub-thr {worst[0]:.4f} at lo={np.round(worst[1], 4).tolist()}"
            print(msg, flush=True)
            depth += 1
            if len(L) and (depth > maxdepth or tot['nodes'] > maxnodes):
                print("RESULT: STOPPED with", len(L), "open boxes", flush=True)
                return
    print(f"initial uniform split: {level} levels ({2 ** level} boxes)")
    print(f"nodes {tot['nodes']}  score exclusions {tot['excl']}  geometric exclusions {tot['empty']}  max depth {depth - 1}")
    print("smallest margin thr - ub among score exclusions:", {T: float(f'{v:.3g}') for T, v in mm.items()})
    print(f"largest bound among score-excluded boxes: {maxub:.6f}")
    print("RESULT: ALL BOXES EXCLUDED")
    print(f"elapsed {time.time()-t0:.0f} s")


if __name__ == '__main__':
    if sys.argv[1] == 'control':
        control()
    elif sys.argv[1] == 'bfs':
        bfs(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif sys.argv[1] == 'run':
        from multiprocessing import Pool
        nproc = int(sys.argv[2])
        level = int(sys.argv[3]) if len(sys.argv) > 3 else 9
        maxnodes = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 8
        t0 = time.time()
        L, H = initial_boxes(level)
        jobs = [(L[i], H[i], level, maxnodes, 256) for i in range(len(L))]
        tot = dict(nodes=0, excl=0, empty=0, maxdepth=0)
        mm = {LTHR: 9.0, 8.611: 9.0, 8.571: 9.0}
        fails = []
        with Pool(nproc) as pool:
            for k, s in enumerate(pool.imap_unordered(solve, jobs)):
                for key in ('nodes', 'excl', 'empty'):
                    tot[key] += s[key]
                tot['maxdepth'] = max(tot['maxdepth'], s['maxdepth'])
                for T in mm:
                    mm[T] = min(mm[T], s['minmargin'][T])
                if 'fail' in s:
                    fails.append(s['fail'])
                    print('FAIL', s['fail'], flush=True)
                if (k + 1) % 64 == 0:
                    print(f"{k+1}/{len(jobs)} subtrees, nodes {tot['nodes']}, {time.time()-t0:.0f}s", flush=True)
        print(f"initial split level {level}: {len(jobs)} subtrees")
        print(f"nodes {tot['nodes']}  score exclusions {tot['excl']}  geometric exclusions {tot['empty']}  "
              f"max depth {tot['maxdepth']}")
        print("smallest margin thr - ub among score exclusions:",
              {T: round(v, 6) for T, v in mm.items()})
        print("RESULT:", "ALL BOXES EXCLUDED" if not fails else f"{len(fails)} subtrees FAILED")
        print(f"elapsed {time.time()-t0:.0f} s")
