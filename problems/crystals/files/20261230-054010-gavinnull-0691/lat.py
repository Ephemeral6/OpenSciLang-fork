"""Rigorous upper bound for R(L) = E3^2/E6 on a box of reduced Gram parameters
x = (b, c, d, e, f),  G = [[1, f, e], [f, b, d], [e, d, c]].

E_s = sum_{n != 0} a_s(q_n) + C_s / sqrt(det G) - h_s + eps_s,   0 <= eps_s,
a_s(q) = e^{-beta q} e_{s-1}(beta q) / q^s,  beta = 3/8.
Retained real-space set per box: |n|_inf <= KC and q_min(n) <= QSTAR.
Discarded real-space terms (all have |x|^2 > QSTAR on the box) and eps_3 go into
DELTA3; for E6 they are dropped (all >= 0)."""
from fractions import Fraction as Fr
import itertools
import numpy as np
import flint
import ia
from ia import iadd, isub, imul, isqr, idivpos, iscal, imag, dn, up, gam

KC = 12
QSTAR = 36.0
T0 = 0.2131                     # need G - T0 I > 0 so that q(n) >= T0 |n|^2
assert T0 * (KC + 1) ** 2 > QSTAR
BETA = ia.BETA

# half cube of n (first nonzero coordinate positive)
_ns = [n for n in itertools.product(range(-KC, KC + 1), repeat=3)
       if n != (0, 0, 0) and next(v for v in n if v != 0) > 0]
NS = np.array(_ns, dtype=np.int64)
N1SQ = (NS[:, 0] ** 2).astype(np.float64)
# q = n1^2 + P . x,  x = (b, c, d, e, f)
P = np.stack([NS[:, 1] ** 2, NS[:, 2] ** 2, 2 * NS[:, 1] * NS[:, 2],
              2 * NS[:, 0] * NS[:, 2], 2 * NS[:, 0] * NS[:, 1]], axis=1).astype(np.float64)
PABS = np.abs(P)
PP = np.einsum('na,nb->nab', P, P)
IU = np.triu_indices(5)
PP15 = PP[:, IU[0], IU[1]]
PPOS = np.maximum(P, 0.0)
PNEG = np.maximum(-P, 0.0)
PPPOS = np.maximum(PP15, 0.0)
PPNEG = np.maximum(-PP15, 0.0)
NTERM = len(NS)

C3, H3 = ia.ewald_consts(3)
C6, H6 = ia.ewald_consts(6)

# relative error bound of one computed term a_s^{(k)} (s+k <= 8): exp, e_m Horner
# (m <= 7, z rounded once), q^p (p <= 8), three more products/divisions.
EPS_T = ia.RHO_EXP + ia.gam(3 * 7 + 1) + ia.gam(8) + ia.gam(3)
# a weighted sum of N terms with exact nonnegative weights: relative error bound
ETA = EPS_T + ia.gam(NTERM) + EPS_T * ia.gam(NTERM)
ETA_F = float(ETA) * 2.0
assert ETA_F < 1e-9


def fact(n):
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


EM = {}   # coefficients of e_m


def poly_e(m, z):
    """e_m(z) = sum_{k<=m} z^k/k!, positive Horner."""
    v = np.full_like(z, ia.COEF[m])
    for k in range(m - 1, -1, -1):
        v = v * z + ia.COEF[k]
    return v


def a_terms(q, E, s, k):
    """|a_s^{(k)}(q)| (float approximation within EPS_T relative), given E ~ exp(-beta q)."""
    z = BETA * q
    c = float(fact(s + k - 1) // fact(s - 1))
    qp = q.copy()
    for _ in range(s + k - 1):
        qp = qp * q
    return c * (E * poly_e(s + k - 1, z)) / qp


def tail_const(s):
    """Upper bound on sum over lattice points with |x|^2 >= QSTAR of a_s(|x|^2),
    valid for any lattice with minimum distance >= 1:
    a_s(q) <= a_s(Q) e^{-beta (q - Q)},  and Abel summation with N(r) <= (2r+1)^3."""
    b = flint.arb(3) / 8
    Q = flint.arb(int(QSTAR))
    rho = Q.sqrt()
    em = sum(((b * Q) ** k) / flint.arb(k + 1).gamma() for k in range(s))
    aQ = (-(b * Q)).exp() * em / Q ** s
    # J = int_rho^inf (2r+1)^3 * 2 b r e^{-b (r^2 - rho^2)} dr ;  (2r+1)^3 * r = 8r^4+12r^3+6r^2+r
    # I_k = int_rho^inf r^k e^{-b(r^2-rho^2)} dr
    I = {}
    I[0] = (flint.arb.pi() / b).sqrt() / 2 * (b.sqrt() * rho).erfc() * (b * Q).exp()
    I[1] = 1 / (2 * b)
    for k in range(2, 5):
        I[k] = rho ** (k - 1) / (2 * b) + (k - 1) / (2 * b) * I[k - 2]
    J = 2 * b * (8 * I[4] + 12 * I[3] + 6 * I[2] + I[1])
    return ia.arb_to_iv(aQ * J)[1]


TAIL3 = tail_const(3)


def box_bound(xc, dl, Rstar):
    """xc, dl: (B,5) arrays (dyadic, exact).  Returns dict of per-box results."""
    B = xc.shape[0]
    out = {}
    lo = xc - dl
    hi = xc + dl                      # exact (dyadic, small)
    X = [(lo[:, a], hi[:, a]) for a in range(5)]
    b_, c_, d_, e_, f_ = X
    one = (np.ones(B), np.ones(B))
    # ---- certify G - T0 I > 0 (Sylvester) on the box
    t = ia.pt(np.full(B, T0))
    a11 = isub(one, t)
    bt = isub(b_, t)
    ct = isub(c_, t)
    m2 = isub(imul(a11, bt), isqr(f_))
    det_t = isub(iadd(isub(isub(imul(a11, imul(bt, ct)), imul(a11, isqr(d_))), imul(isqr(f_), ct)),
                      iscal(2.0, imul(d_, imul(e_, f_)))), imul(isqr(e_), bt))
    pd_ok = (a11[0] > 0) & (m2[0] > 0) & (det_t[0] > 0)
    out['pd_ok'] = pd_ok
    # ---- q ranges (exact)
    qc = N1SQ[None, :] + xc @ P.T
    w = dl @ PABS.T
    qmin = qc - w
    qmax = qc + w
    keep = (qmin <= QSTAR)
    cols = np.nonzero(keep.any(axis=0))[0]
    qc, qmin, qmax, keep = qc[:, cols], qmin[:, cols], qmax[:, cols], keep[:, cols]
    qmin_safe = np.where(keep, qmin, 1.0)
    qmax_safe = np.where(keep, qmax, 1.0)
    qc_safe = np.where(keep, qc, 1.0)
    mask = keep.astype(np.float64)
    Pp, Pn = PPOS[cols], PNEG[cols]
    PPp, PPn = PPPOS[cols], PPNEG[cols]
    _, Ehi_min, Emin = ia.exp_neg(BETA * qmin_safe)
    Elo_max, _, Emax = ia.exp_neg(BETA * qmax_safe)
    big_max = (BETA * qmax_safe) > ia.ZCAP
    _, _, Ec = ia.exp_neg(BETA * qc_safe)
    big_c = ((BETA * qc_safe) > ia.ZCAP) & keep
    pd_ok &= ~big_c.any(axis=1)
    lo_f = 1.0 - ETA_F
    hi_f = 1.0 + ETA_F

    def S(wt, M=None):
        v = (wt * mask).sum(axis=1) if M is None else (wt * mask) @ M
        return v

    def sums(s):
        r = {}
        a0c = a_terms(qc_safe, Ec, s, 0)
        a1c = a_terms(qc_safe, Ec, s, 1)
        a0n = a_terms(qmin_safe, Emin, s, 0)
        a0x = np.where(big_max, 0.0, a_terms(qmax_safe, Emax, s, 0))
        a1n = a_terms(qmin_safe, Emin, s, 1)
        a1x = np.where(big_max, 0.0, a_terms(qmax_safe, Emax, s, 1))
        a2n = a_terms(qmin_safe, Emin, s, 2)
        a2x = np.where(big_max, 0.0, a_terms(qmax_safe, Emax, s, 2))
        # value, centre and box (factor 2: +n and -n)
        v = 2.0 * S(a0c)
        r['F0c'] = (dn(v * lo_f), up(v * hi_f))
        v1, v2 = 2.0 * S(a0x), 2.0 * S(a0n)
        r['F0b'] = (dn(v1 * lo_f), up(v2 * hi_f))
        # gradient at centre: -sum a1c P
        gp, gn = 2.0 * S(a1c, Pp), 2.0 * S(a1c, Pn)
        r['F1c'] = isub((dn(gn * lo_f), up(gn * hi_f)), (dn(gp * lo_f), up(gp * hi_f)))
        # gradient on box
        pn_, px_ = 2.0 * S(a1n, Pp), 2.0 * S(a1x, Pp)
        nn_, nx_ = 2.0 * S(a1n, Pn), 2.0 * S(a1x, Pn)
        glo = isub((dn(nx_ * lo_f), up(nx_ * hi_f)), (dn(pn_ * lo_f), up(pn_ * hi_f)))[0]
        ghi = isub((dn(nn_ * lo_f), up(nn_ * hi_f)), (dn(px_ * lo_f), up(px_ * hi_f)))[1]
        r['F1b'] = (glo, ghi)
        # Hessian on box (15 upper entries)
        hp_n, hp_x = 2.0 * S(a2n, PPp), 2.0 * S(a2x, PPp)
        hn_n, hn_x = 2.0 * S(a2n, PPn), 2.0 * S(a2x, PPn)
        hlo = isub((dn(hp_x * lo_f), up(hp_x * hi_f)), (dn(hn_n * lo_f), up(hn_n * hi_f)))[0]
        hhi = isub((dn(hp_n * lo_f), up(hp_n * hi_f)), (dn(hn_x * lo_f), up(hn_x * hi_f)))[1]
        r['F2b'] = (hlo, hhi)
        return r

    R3 = sums(3)
    R6 = sums(6)
    # ---- det G, its gradient and Hessian, on the box and at the centre
    def detstuff(b_, c_, d_, e_, f_):
        D = isub(iadd(isub(isub(imul(b_, c_), isqr(d_)), imul(isqr(f_), c_)),
                      iscal(2.0, imul(d_, imul(e_, f_)))), imul(isqr(e_), b_))
        g = [isub(c_, isqr(e_)), isub(b_, isqr(f_)),
             iscal(2.0, isub(imul(e_, f_), d_)),
             iscal(2.0, isub(imul(d_, f_), imul(e_, b_))),
             iscal(2.0, isub(imul(d_, e_), imul(f_, c_)))]
        z = (np.zeros(B), np.zeros(B))
        o = (np.ones(B), np.ones(B))
        H = [[None] * 5 for _ in range(5)]
        H[0][0] = z; H[0][1] = o; H[0][2] = z; H[0][3] = iscal(-2.0, e_); H[0][4] = z
        H[1][1] = z; H[1][2] = z; H[1][3] = z; H[1][4] = iscal(-2.0, f_)
        H[2][2] = (np.full(B, -2.0), np.full(B, -2.0)); H[2][3] = iscal(2.0, f_); H[2][4] = iscal(2.0, e_)
        H[3][3] = iscal(-2.0, b_); H[3][4] = iscal(2.0, d_)
        H[4][4] = iscal(-2.0, c_)
        return D, g, H
    Db, gDb, HDb = detstuff(*X)
    Xc = [ia.pt(xc[:, a]) for a in range(5)]
    Dc, gDc, _ = detstuff(*Xc)
    pd_ok &= (Db[0] > 0) & (Dc[0] > 0)
    Dbs = (np.where(pd_ok, Db[0], 1.0), np.where(pd_ok, Db[1], 1.0))
    Dcs = (np.where(pd_ok, Dc[0], 1.0), np.where(pd_ok, Dc[1], 1.0))

    def rsqrt(D):   # D^{-1/2} for D > 0
        sl = dn(np.sqrt(D[0]))
        sh = up(np.sqrt(D[1]))
        return dn(1.0 / sh), up(1.0 / sl)
    ri_b = rsqrt(Dbs)
    ri_c = rsqrt(Dcs)
    rD_b = idivpos(ia.pt(np.ones(B)), Dbs)
    p32_b = imul(ri_b, rD_b)            # D^{-3/2}
    p52_b = imul(p32_b, rD_b)           # D^{-5/2}
    rD_c = idivpos(ia.pt(np.ones(B)), Dcs)
    p32_c = imul(ri_c, rD_c)

    def full(Rs, Cs, hs):
        Civ = (np.full(B, Cs[0]), np.full(B, Cs[1]))
        hiv = (np.full(B, hs[0]), np.full(B, hs[1]))
        F0c = isub(iadd(Rs['F0c'], imul(Civ, ri_c)), hiv)
        F0b = isub(iadd(Rs['F0b'], imul(Civ, ri_b)), hiv)
        F1c, F1b = [], []
        k = 0
        for a in range(5):
            dphi_c = iscal(-0.5, imul(Civ, imul(p32_c, gDc[a])))
            dphi_b = iscal(-0.5, imul(Civ, imul(p32_b, gDb[a])))
            F1c.append(iadd((Rs['F1c'][0][:, a], Rs['F1c'][1][:, a]), dphi_c))
            F1b.append(iadd((Rs['F1b'][0][:, a], Rs['F1b'][1][:, a]), dphi_b))
        F2b = [[None] * 5 for _ in range(5)]
        for k, (a, bb) in enumerate(zip(*IU)):
            t1 = iscal(0.75, imul(p52_b, imul(gDb[a], gDb[bb])))
            t2 = iscal(0.5, imul(p32_b, HDb[a][bb]))
            dphi2 = imul(Civ, isub(t1, t2))
            v = iadd((Rs['F2b'][0][:, k], Rs['F2b'][1][:, k]), dphi2)
            F2b[a][bb] = v
            F2b[bb][a] = v
        return F0c, F0b, F1c, F1b, F2b

    F3c, F3b, G3c, G3b, H3b = full(R3, C3, H3)
    F6c, F6b, G6c, G6b, H6b = full(R6, C6, H6)
    pd_ok &= (F6b[0] > 0) & (F3b[0] > 0) & (F6c[0] > 0)
    F6bs = (np.where(pd_ok, F6b[0], 1.0), F6b[1])
    F6cs = (np.where(pd_ok, F6c[0], 1.0), F6c[1])
    F3bs = (np.where(pd_ok, F3b[0], 1.0), F3b[1])
    # ---- DELTA3: discarded real-space terms + reciprocal error of E3
    # nu >= lambda_max(G) by Gershgorin
    ab = lambda v: imag(v)
    nu = np.maximum.reduce([1.0 + ab(f_) + ab(e_), b_[1] + ab(f_) + ab(d_),
                            c_[1] + ab(e_) + ab(d_)])
    nu = up(up(nu))
    zr = dn(ia.PI2_OVER_BETA_LO / nu)
    _, rr, _ = ia.exp_neg(zr)
    th = up(1.0 + up(2.0 * up(rr / dn(1.0 - rr))))
    srec = up(up(th * th) * th) - 1.0
    srec = up(srec)
    eps3 = up(up(C3[1] * ri_b[1]) * srec)
    delta3 = up(eps3 + TAIL3)
    out['delta3'] = delta3
    # ---- zeroth order bound
    num = isqr((F3b[0], up(F3b[1] + delta3)))
    R0 = idivpos(num, F6bs)[1]
    # ---- second-order Taylor bound of Rt = F3^2/F6 about the centre
    rho_c = idivpos(F3c, F6cs)
    Rtc = idivpos(isqr(F3c), F6cs)[1]
    lin = np.zeros(B)
    for a in range(5):
        ga = imul(rho_c, isub(iscal(2.0, G3c[a]), imul(rho_c, G6c[a])))
        lin = up(lin + up(imag(ga) * dl[:, a]))
    rho_b = idivpos(F3b, F6bs)
    wsum = np.zeros(B)
    for a in range(5):
        wa = isub(G3b[a], imul(rho_b, G6b[a]))
        wsum = up(wsum + up(imag(wa) * dl[:, a]))
    term_w = up(up(2.0 * up(wsum * wsum)) / F6bs[0])
    M = [[isub(iscal(2.0, H3b[a][bb]), imul(rho_b, H6b[a][bb])) for bb in range(5)] for a in range(5)]
    negdef = chol_negdef(M, B)
    qm = np.zeros(B)
    for a in range(5):
        for bb in range(5):
            if a == bb:
                v = up(np.maximum(M[a][a][1], 0.0) * up(dl[:, a] * dl[:, a]))
            else:
                v = up(imag(M[a][bb]) * up(dl[:, a] * dl[:, bb]))
            qm = up(qm + v)
    qm = np.where(negdef, 0.0, qm)
    term_m = up(rho_b[1] * qm)
    quad = up(0.5 * up(term_w + term_m))
    RT = up(up(Rtc + lin) + quad)
    fac = up(1.0 + up(delta3 / F3bs[0]))
    R2 = up(RT * up(fac * fac))
    bound = np.minimum(R0, R2)
    bound = np.where(pd_ok, bound, np.inf)
    out['bound'] = bound
    out['R0'] = R0
    out['R2'] = np.where(pd_ok, R2, np.inf)
    out['Rtc'] = Rtc
    out['negdef'] = negdef
    # for fcc_value.py only (not used by the branch and bound)
    out['F3c'], out['F6c'], out['srec'], out['ri_c'] = F3c, F6c, srec, ri_c
    # splitting score per axis
    sc = np.zeros((B, 5))
    for a in range(5):
        ga = imul(rho_c, isub(iscal(2.0, G3c[a]), imul(rho_c, G6c[a])))
        s_a = imag(ga) * dl[:, a]
        for bb in range(5):
            s_a = s_a + rho_b[1] * imag(M[a][bb]) * dl[:, a] * dl[:, bb]
        sc[:, a] = s_a
    out['score'] = np.where(np.isfinite(sc), sc, 0.0)
    return out


def chol_negdef(M, B):
    """Interval Cholesky of -M; success proves every symmetric matrix in -M is
    positive definite, i.e. M < 0."""
    A = [[(dn(-M[i][j][1]), up(-M[i][j][0])) for j in range(5)] for i in range(5)]
    ok = np.ones(B, dtype=bool)
    L = [[None] * 5 for _ in range(5)]
    for j in range(5):
        s = A[j][j]
        for k in range(j):
            s = isub(s, isqr(L[j][k]))
        ok &= s[0] > 0
        sl = np.where(ok, s[0], 1.0)
        sh = np.where(ok, s[1], 1.0)
        Ljj = (dn(np.sqrt(sl)), up(np.sqrt(sh)))
        L[j][j] = Ljj
        for i in range(j + 1, 5):
            t = A[i][j]
            for k in range(j):
                t = isub(t, imul(L[i][k], L[j][k]))
            L[i][j] = idivpos(t, Ljj)
    return ok
