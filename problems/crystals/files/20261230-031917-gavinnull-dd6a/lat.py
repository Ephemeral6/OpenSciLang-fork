"""Rigorous upper bound of R(L) = E3(L)^2/E6(L) over boxes of reduced Gram matrices.

Gram matrix G(x) = [[1, f, e], [f, b, d], [e, d, c]], x = (b, c, d, e, f).
E_s = sum_{n != 0} q_n^{-s},  q_n = n^T G n.  Free-scale LJ energy = -R/2.

Ewald split with beta = pi*alpha = 5/16 (exact):
  E_s = sum_{n!=0} a_s(q_n) + C_s/sqrt(det G) - h_s + eps_s,
  a_s(q) = Gamma(s, beta q)/(Gamma(s) q^s),
  C_s = pi^{3/2} beta^{s-3/2}/(Gamma(s)(s-3/2)),  h_s = beta^s/s!,
  0 <= eps_s <= (C_s/sqrt(det G)) * sum_{m != 0} exp(-pi^2 m^T G^{-1} m / beta).
a_s^{(k)}(q) = (-1)^k (s+k-1)!/(s-1)! * exp(-beta q) e_{s+k-1}(beta q) / q^{s+k}.
"""
import numpy as np
from math import factorial
from fractions import Fraction
from ivl import I, dn, up, expneg, poly_e, ipow_pos, sum_pos, dot_I, stack, frac_I, gam, expneg_fast, EXP_REL, INVFACT_F, UNIT
from flint import arb, ctx

ctx.prec = 200
BETA = 5.0/16.0
QSTAR = 50.0      # terms with q_min > QSTAR (for the whole batch) go to the crude tail


def arbI(a):
    return I(dn(float(a.lower())), up(float(a.upper())))


PI = arb.pi()
C_S = {3: arbI(PI**1.5*arb(BETA)**1.5/(2*arb(1.5))),
       6: arbI(PI**1.5*arb(BETA)**4.5/(120*arb(4.5)))}
H_S = {3: frac_I(Fraction(5, 16)**3/6), 6: frac_I(Fraction(5, 16)**6/720)}
PI2_OVER_BETA = arbI(PI**2/arb(BETA))

KMAX = 40
_r = np.arange(-KMAX, KMAX+1)
_N = np.array(np.meshgrid(_r, _r, _r, indexing='ij')).reshape(3, -1).T
_half = (_N[:, 0] > 0) | ((_N[:, 0] == 0) & (_N[:, 1] > 0)) | ((_N[:, 0] == 0) & (_N[:, 1] == 0) & (_N[:, 2] > 0))
NALL = _N[_half]
NINF = np.abs(NALL).max(axis=1)
order = np.argsort(NINF, kind='stable')
NALL = NALL[order]
NINF = NINF[order]


def Pmat(N):
    n1, n2, n3 = (N[:, i].astype(float) for i in range(3))
    P = np.stack([n2*n2, n3*n3, 2*n2*n3, 2*n1*n3, 2*n1*n2], axis=1)
    return n1*n1, P


IU = np.triu_indices(5)


def a_derivs(s, q, ks, E=None):
    """enclosures of |a_s^{(k)}(q)| for k in ks; q exact positive floats; E = enclosure of exp(-BETA q)."""
    z = BETA*q
    if E is None:
        E = expneg(z)
    out = {}
    for k in ks:
        m = s + k - 1
        coef = factorial(s+k-1)//factorial(s-1)
        out[k] = E*poly_e(z, m)*float(coef)/ipow_pos(q, s+k)
    return out


RHO = up(EXP_REL + 60*UNIT)   # relative error bound of a_fast values (positive arithmetic)
SLACK = 1e-250                # absolute slack per term (covers z > 700, where E is returned as 0)


def a_fast(s, q, ks, E):
    """float values of |a_s^{(k)}(q)|, relative error <= RHO (plus SLACK absolute)."""
    z = BETA*q
    out = {}
    for k in ks:
        m = s + k - 1
        h = np.full_like(z, INVFACT_F[m])
        for j in range(m-1, -1, -1):
            h = h*z + INVFACT_F[j]
        qp = q
        for _ in range(s + k - 1):
            qp = qp*q
        coef = float(factorial(s+k-1)//factorial(s-1))
        out[k] = (coef*E)*h/qp
    return out


def fsum_pos(a, rho):
    """enclosure of the sum over the last axis of exact values x with |x - a| <= rho*a + SLACK, a >= 0."""
    n = a.shape[-1]
    g = gam(n + 2)
    s = np.sum(a, axis=-1)
    lo = dn(dn(s*dn((1 - rho)*(1 - 2*g))) - n*SLACK*1.01)
    hi = up(up(s*up((1 + rho)*(1 + 2*g))) + n*SLACK*1.01)
    return I(lo, hi)


def dot_mr(a, M):
    """enclosure of x @ M where x_i = a_i (1 + theta_i rho) +- SLACK, M exact (N,k)."""
    n = M.shape[0]
    g = gam(n + 2)
    c = a @ M
    absM = np.abs(M)
    t = np.abs(a) @ absM
    err = up(up(t*up(2*g + (RHO + UNIT)*(1 + 2*g))) + up(n*SLACK*absM.max()*1.01))
    return I(dn(c - err), up(c + err))


def tail_cube(s, mu, K, Jextra=400):
    """upper bound of sum over |n|_inf > K (full lattice, both signs) of a_s(q_n), given q_n >= mu |n|_inf^2."""
    j = np.arange(K+1, K+1+Jextra, dtype=float)
    # dyadic lower bound of mu j^2 (20 fractional bits) so that BETA*q is exact
    q = np.floor(dn(dn(mu*j)*j)*2.0**20)/2.0**20
    a = a_derivs(s, q, [0])[0]
    cnt = 24*j*j + 2
    t = sum_pos(a*cnt).hi
    # beyond: a_s(q) <= q^{-s} * e^{-bq} e_{s-1}(bq) <= q^{-s}; sum_{j>J} (24j^2+2)(mu j^2)^{-s} <= 26 mu^{-s} J^{3-2s}/(2s-3)
    J = K + Jextra
    t += 26.0*mu**(-s)*J**(3.0-2*s)/(2*s-3)*1.01
    return up(t)


def det_parts(x):
    """x: list of 5 I (b,c,d,e,f). returns D, grad D (list of 5 I), Hessian (5x5 list) as intervals."""
    b, c, d, e, f = x
    D = b*c - d.sq() - c*f.sq() - b*e.sq() + 2.0*(d*e*f)
    g = [c - e.sq(), b - f.sq(), -2.0*d + 2.0*(e*f), -2.0*(b*e) + 2.0*(d*f), -2.0*(c*f) + 2.0*(d*e)]
    z = I(np.zeros_like(b.lo))
    H = [[z]*5 for _ in range(5)]

    def put(i, j, v):
        H[i][j] = v
        H[j][i] = v
    put(0, 1, I(np.ones_like(b.lo)))
    put(0, 3, -2.0*e)
    put(1, 4, -2.0*f)
    put(2, 2, I(np.full_like(b.lo, -2.0)))
    put(2, 3, 2.0*f)
    put(2, 4, 2.0*e)
    put(3, 3, -2.0*b)
    put(3, 4, 2.0*d)
    put(4, 4, -2.0*c)
    return D, g, H


def lam_min_lower(Xc, Dl):
    """rigorous lower bound mu>0 for lambda_min(G) over boxes (nan if not certified)."""
    B = Xc.shape[0]
    G = np.zeros((B, 3, 3))
    b, c, d, e, f = Xc.T
    G[:, 0, 0] = 1; G[:, 1, 1] = b; G[:, 2, 2] = c
    G[:, 0, 1] = G[:, 1, 0] = f; G[:, 0, 2] = G[:, 2, 0] = e; G[:, 1, 2] = G[:, 2, 1] = d
    ev = np.linalg.eigvalsh(G)[:, 0]
    db, dc, dd, de, df = Dl.T
    fro = np.sqrt(db**2 + dc**2 + 2*(dd**2 + de**2 + df**2))*1.0001 + 1e-12
    mu = 0.8*ev - fro
    mu = np.where(mu > 0, mu, np.nan)
    # certify: G(x) - mu I positive definite on box via interval leading minors
    xb = [I(dn(Xc[:, i] - Dl[:, i]), up(Xc[:, i] + Dl[:, i])) for i in range(5)]
    b, c, d, e, f = xb
    m = np.where(np.isnan(mu), 0.0, mu)
    a11 = 1.0 - I(m)
    a22 = b - I(m)
    a33 = c - I(m)
    m1 = a11
    m2 = a11*a22 - f.sq()
    m3 = a11*(a22*a33 - d.sq()) - f*(f*a33 - d*e) + e*(f*d - a22*e)
    ok = (m1.lo > 0) & (m2.lo > 0) & (m3.lo > 0) & ~np.isnan(mu)
    return np.where(ok, dn(m), np.nan)


def lam_max_upper(Xc, Dl):
    """Gershgorin upper bound for lambda_max(G) over boxes."""
    hi = np.abs(Xc) + Dl
    b, c, d, e, f = hi.T
    r = np.maximum(np.maximum(1 + f + e, f + b + d), e + d + c)
    return up(up(r)*1.000001)


def box_bound(Xc, Dl, verbose=False):
    """Xc, Dl: (B,5) exact dyadic centres and half widths. Returns upper bound of R over each box (inf if failed)."""
    B = Xc.shape[0]
    # exactness of q = n1^2 + P.x and p = |P|.delta in float64 requires dyadic data with bounded denominators
    assert np.all(Xc*2.0**30 == np.round(Xc*2.0**30)) and np.all(Dl*2.0**30 == np.round(Dl*2.0**30))
    assert np.abs(Xc).max() < 16 and Dl.max() < 16
    mu = lam_min_lower(Xc, Dl)
    res = np.full(B, np.inf)
    good = ~np.isnan(mu)
    if not good.any():
        return res, {}
    idx = np.nonzero(good)[0]
    Xc, Dl, mu = Xc[idx], Dl[idx], mu[idx]
    B = len(idx)
    mub = mu.min()
    # choose cube size so that outside-cube terms have q >= QSTAR
    K = int(np.ceil(np.sqrt(QSTAR/mub)))
    if K > KMAX:
        return res, {}
    sel = NINF <= K
    N = NALL[sel]
    Q0, P = Pmat(N)
    qc = Q0[None, :] + Xc[:, 0:1]*P[None, :, 0]     # exact (dyadic data, see assertion)
    for a_ in range(1, 5):
        qc = qc + Xc[:, a_:a_+1]*P[None, :, a_]
    absP0 = np.abs(P)
    pp = Dl[:, 0:1]*absP0[None, :, 0]
    for a_ in range(1, 5):
        pp = pp + Dl[:, a_:a_+1]*absP0[None, :, a_]
    qmin = qc - pp
    qmax = qc + pp
    keep = (qmin <= QSTAR).any(axis=0)
    nexcl = int((~keep).sum())
    qc, pp, qmin, qmax, P = qc[:, keep], pp[:, keep], qmin[:, keep], qmax[:, keep], P[keep]
    if (qmin <= 0).any():
        bad = (qmin <= 0).any(axis=1)
        qmin = np.where(qmin <= 0, 1.0, qmin)
    else:
        bad = np.zeros(B, bool)
    PP = (P[:, :, None]*P[:, None, :])[:, IU[0], IU[1]]
    absP = np.abs(P)
    # determinant pieces
    xc = [I(Xc[:, i]) for i in range(5)]
    xb = [I(dn(Xc[:, i] - Dl[:, i]), up(Xc[:, i] + Dl[:, i])) for i in range(5)]
    Dc, gDc, HDc = det_parts(xc)
    Db, gDb, HDb = det_parts(xb)
    Dlo = Db.lo
    bad |= ~(Dlo > 0) | ~(Dc.lo > 0)
    Dlo = np.where(Dlo > 0, Dlo, 1.0)
    Dc = I(np.where(Dc.lo > 0, Dc.lo, 1.0), np.where(Dc.lo > 0, Dc.hi, 1.0))
    Dlo_I = I(Dlo)
    D1 = I(np.zeros(B))
    for a in range(5):
        D1 = D1 + I(gDb[a].abs_hi())*I(Dl[:, a])
    D2 = I(np.zeros(B))
    for a in range(5):
        for bb in range(5):
            D2 = D2 + I(HDb[a][bb].abs_hi())*I(Dl[:, a])*I(Dl[:, bb])
    db_, dc_, dd_, de_, df_ = (I(Dl[:, i]) for i in range(5))
    D3 = 6.0*(dc_*df_.sq()) + 6.0*(db_*de_.sq()) + 12.0*(dd_*de_*df_)
    sDlo = Dlo_I.sqrt()
    w_hi = (1.0/sDlo).hi
    w_lo = (1.0/I(np.where(Db.hi > 0, Db.hi, 1.0)).sqrt()).lo
    Dm32 = 1.0/(Dlo_I*sDlo)
    Dm52 = Dm32/Dlo_I
    Dm72 = Dm52/Dlo_I
    W1 = (0.5*Dm32*D1).hi
    W2 = (0.75*Dm52*D1.sq() + 0.5*Dm32*D2).hi
    W3 = (1.875*Dm72*D1*D1.sq() + 2.25*Dm52*D1*D2 + 0.5*Dm32*D3).hi
    # w at centre
    sDc = Dc.sqrt()
    wc = 1.0/sDc
    wc32 = wc/Dc
    wc52 = wc32/Dc
    gw = [-0.5*wc32*gDc[a] for a in range(5)]
    Hw = [[0.75*wc52*gDc[a]*gDc[bb] - 0.5*wc32*HDc[a][bb] for bb in range(5)] for a in range(5)]

    info = {}
    S = {}
    Ec, Emin, Emax = expneg_fast(BETA*qc), expneg_fast(BETA*qmin), expneg_fast(BETA*qmax)
    pp2 = pp*pp
    pp3 = pp2*pp
    for s in (3, 6):
        Cs, hs = C_S[s], H_S[s]
        ac = a_fast(s, qc, [0, 1, 2], Ec)
        amin = a_fast(s, qmin, [0, 1, 2, 3], Emin)
        amax0 = a_fast(s, qmax, [0], Emax)[0]
        val = 2.0*fsum_pos(ac[0], RHO) + Cs*wc - hs
        grad_t = dot_mr(-ac[1], P)*2.0               # (B,5)
        hess_t = dot_mr(ac[2], PP)*2.0               # (B,15)
        rng_lo = (2.0*fsum_pos(amax0, RHO) + Cs*I(w_lo) - hs).lo
        rng_hi = (2.0*fsum_pos(amin[0], RHO) + Cs*I(w_hi) - hs).hi
        Uk = {}
        for k, Wk, pk in ((1, W1, pp), (2, W2, pp2), (3, W3, pp3)):
            Uk[k] = (2.0*fsum_pos(amin[k]*pk, RHO + 8*UNIT) + Cs*I(Wk)).hi
        grad = [grad_t[:, a] + Cs*gw[a] for a in range(5)]
        H = [[None]*5 for _ in range(5)]
        t = 0
        for a in range(5):
            for bb in range(a, 5):
                H[a][bb] = hess_t[:, t] + Cs*Hw[a][bb]
                H[bb][a] = H[a][bb]
                t += 1
        S[s] = dict(val=val, grad=grad, H=H, lo=rng_lo, hi=rng_hi, U=Uk)
    u, v = S[3], S[6]
    bad |= ~(v['lo'] > 0) | ~(u['lo'] > 0)
    # crude tails into Delta3 (outside cube + excluded columns) and reciprocal error
    a_q = a_derivs(3, np.array([QSTAR]), [0])[0].hi[0]
    T3 = up(tail_cube(3, mub, K) + up(2.0*nexcl*a_q*1.0001))
    nu = lam_max_upper(Xc, Dl)
    zr = dn((PI2_OVER_BETA.lo)/nu)
    r = expneg(zr).hi
    theta = up(1.0 + up(2.0*r/dn(1.0 - r**3)))
    sumk = up(up(theta*theta*theta*1.0000001) - 1.0)
    eps3 = (C_S[3]*I(sumk)/sDlo).hi
    Delta3 = up(up(T3 + eps3)*1.0000001)
    # centre Taylor data for Rt = u^2/v
    u0, v0 = u['val'], v['val']
    gu, gv = u['grad'], v['grad']
    Hu, Hv = u['H'], v['H']
    R0 = u0.sq()/v0
    gR = [2.0*u0*gu[a]/v0 - u0.sq()*gv[a]/v0.sq() for a in range(5)]
    v02 = v0.sq()
    v03 = v02*v0
    HR = [[None]*5 for _ in range(5)]
    for a in range(5):
        for bb in range(a, 5):
            h = (2.0*gu[a]*gu[bb]/v0 + 2.0*u0*Hu[a][bb]/v0
                 - 2.0*u0*(gu[a]*gv[bb] + gv[a]*gu[bb])/v02
                 - u0.sq()*Hv[a][bb]/v02 + 2.0*u0.sq()*gv[a]*gv[bb]/v03)
            HR[a][bb] = h
            HR[bb][a] = h
    gRI = stack(gR, axis=-1)                         # (B,5)
    HRI = stack([stack(row, axis=-1) for row in HR], axis=-2)   # (B,5,5)
    # quadratic maximum over the box: g.h + 1/2 h^T H h, |h_a| <= Dl_a
    Hm, Hr = HRI.midrad()
    gm, gr = gRI.midrad()
    lmax = np.linalg.eigvalsh(Hm)[:, -1]
    # Frobenius norm of the radius matrix, rounded up rigorously (25 positive terms: relative error < 30u)
    radF = up(up(np.sqrt(up(up((Hr*Hr).sum(axis=(1, 2)))*(1 + 1e-12))))*(1 + 1e-12))
    sigma = np.maximum(0.0, lmax + 3*radF + 1e-9*(1 + np.abs(lmax)))
    # M = sigma I - H ; certify M_mid - tau I > 0 with tau = radF
    eye = np.eye(5)[None]
    Mm = sigma[:, None, None]*eye - Hm
    Tm = I(sigma[:, None, None]*eye) - I(Hm) - I(radF[:, None, None]*eye)
    ok_pd = chol_pd(Tm)
    y = np.zeros_like(gm)
    if ok_pd.any():
        y[ok_pd] = np.linalg.solve(Mm[ok_pd], gm[ok_pd][..., None])[..., 0]
    MI = I(sigma[:, None, None]*eye) - HRI
    yI = I(y)
    My = [sum_list([MI[:, a, bb]*yI[:, bb] for bb in range(5)]) for a in range(5)]
    yMy = sum_list([yI[:, a]*My[a] for a in range(5)])
    res_lin = sum_list([I((gRI[:, a] - My[a]).abs_hi())*I(Dl[:, a]) for a in range(5)])
    quad = 0.5*yMy + res_lin + 0.5*I(sigma)*sum_list([I(Dl[:, a]).sq() for a in range(5)])
    # crude fallback
    crude = sum_list([I(gRI[:, a].abs_hi())*I(Dl[:, a]) for a in range(5)])
    crude = crude + 0.5*sum_list([I(HRI[:, a, bb].abs_hi())*I(Dl[:, a])*I(Dl[:, bb]) for a in range(5) for bb in range(5)])
    qb = np.where(ok_pd, np.minimum(quad.hi, crude.hi), crude.hi)
    # third derivative bound of Rt = u^2 * (1/v) along any segment in the box
    U0 = I(u['hi'])
    U1, U2, U3 = (I(u['U'][k]) for k in (1, 2, 3))
    V1, V2, V3 = (I(v['U'][k]) for k in (1, 2, 3))
    vm = I(v['lo'])
    s3 = 6.0*U1*U2 + 2.0*U0*U3
    s2 = 2.0*U1.sq() + 2.0*U0*U2
    s1 = 2.0*U0*U1
    s0 = U0.sq()
    w0 = 1.0/vm
    w1 = V1/vm.sq()
    w2 = 2.0*V1.sq()/(vm.sq()*vm) + V2/vm.sq()
    w3 = 6.0*V1*V1.sq()/(vm.sq().sq()) + 6.0*V1*V2/(vm.sq()*vm) + V3/vm.sq()
    M3 = s3*w0 + 3.0*s2*w1 + 3.0*s1*w2 + s0*w3
    ub_t = (R0 + I(qb) + M3/6.0).hi
    fac = (1.0 + I(Delta3)/I(u['lo'])).sq()
    ub = (I(ub_t)*fac).hi
    ub = np.where(bad, np.inf, ub)
    res[idx] = ub
    if verbose:
        info = dict(g=gm, H=Hm, R0=R0.hi, quad=qb, M3=M3.hi/6, Delta3=Delta3, ok_pd=ok_pd, K=K, nterms=P.shape[0],
                    nexcl=nexcl, sigma=sigma, u=(u['lo'], u['hi']), v=(v['lo'], v['hi']))
    return res, info


def sum_list(lst):
    s = lst[0]
    for x in lst[1:]:
        s = s + x
    return s


def chol_pd(M):
    """rigorous check that every symmetric matrix in the interval matrix M (B,n,n) is positive definite
    (interval symmetric Gaussian elimination; all pivots must have positive lower bound)."""
    B, n, _ = M.lo.shape
    A = [[M[:, i, j] for j in range(n)] for i in range(n)]
    ok = np.ones(B, bool)
    for k in range(n):
        piv = A[k][k]
        ok &= piv.lo > 0
        pv = I(np.where(piv.lo > 0, piv.lo, 1.0), np.where(piv.lo > 0, piv.hi, 1.0))
        for i in range(k+1, n):
            lik = A[i][k]/pv
            for j in range(k+1, i+1):
                A[i][j] = A[i][j] - lik*A[j][k]
                A[j][i] = A[i][j]
    return ok
