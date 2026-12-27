"""Full first-order load for d rho = eps rho0 Y20 in the shell (vp, vs fixed),
symmetric 'volume' gravitational form extended into the fluid, angular
integrals by quadrature.  Uses slipcheck.py for the background FE."""
import math, sys
import numpy as np, scipy.sparse.linalg as spl
import slipcheck as S

A, L, GN = S.A, S.L, S.GN
N22 = 0.25 * math.sqrt(15 / math.pi)
N20 = math.sqrt(5 / (16 * math.pi))
ct, wt = np.polynomial.legendre.leggauss(16)
nphi = 16
ph = 2 * math.pi * np.arange(nphi) / nphi
C, PH = np.meshgrid(ct, ph, indexing='ij')
SN = np.sqrt(1 - C**2)
WA = np.outer(wt, np.full(nphi, 2 * math.pi / nphi))
c2, s2 = np.cos(2 * PH), np.sin(2 * PH)
Y = N22 * SN**2 * c2
Yt = 2 * N22 * SN * C * c2
Ytt = 2 * N22 * (C**2 - SN**2) * c2
Yp_s = -2 * N22 * SN * s2               # Y_phi / sin
Ytp = -4 * N22 * SN * C * s2
Ytp_s = -4 * N22 * C * s2               # Y_theta_phi / sin
Ypp_s = -4 * N22 * SN * c2              # Y_phi_phi / sin
Z = N20 * (3 * C**2 - 1)
Zt = -6 * N20 * C * SN
Ztt = -6 * N20 * (C**2 - SN**2)
J_quad = np.sum(WA * Y * Y * Z)


def grad(r, f, dr, dt, dps):
    """G[i][j] = d_i f_j in spherical comps; f, dr, dt = lists of 3 arrays;
    dps = (d_phi f_j)/sin(theta)."""
    fr, ft, fp = f
    cot = C / SN
    G = [[dr[0], dr[1], dr[2]],
         [(dt[0] - ft) / r, (dt[1] + fr) / r, dt[2] / r],
         [dps[0] / r - fp / r, dps[1] / r - fp * cot / r, dps[2] / r + fr / r + ft * cot / r]]
    return G


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vGw(v, G, w):
    return sum(v[i] * G[i][j] * w[j] for i in range(3) for j in range(3))


def tr(G):
    return G[0][0] + G[1][1] + G[2][2]


def ddot_dev(Ga, Gb):
    ta, tb = tr(Ga), tr(Gb)
    s = 0
    for i in range(3):
        for j in range(3):
            sa = 0.5 * (Ga[i][j] + Ga[j][i]) - (ta / 3 if i == j else 0)
            sb = 0.5 * (Gb[i][j] + Gb[j][i]) - (tb / 3 if i == j else 0)
            s = s + sa * sb
    return s


def sph_field(Ur, dUr, Vr, dVr):
    """vector U Y rhat + V grad1 Y and its pieces"""
    f = [Ur * Y, Vr * Yt, Vr * Yp_s]
    dr = [dUr * Y, dVr * Yt, dVr * Yp_s]
    dt = [Ur * Yt, Vr * Ytt, Vr * (-2 * N22 * C * s2)]
    dps = [Ur * Yp_s, Vr * Ytp_s, Vr * (-4 * N22 * c2)]
    return f, dr, dt, dps


def Qall(r):
    """static potential perturbation Q, Q', Q'' (Phi0 convention lap Phi0 = 4 pi G rho)."""
    a0, a1 = S.SHELL[0] / A, S.SHELL[1] / A
    def integ(lo, hi, p):
        if hi <= lo:
            return 0.0
        x = 0.5 * (hi - lo) * S.GX + 0.5 * (hi + lo)
        return 0.5 * (hi - lo) * np.sum(S.GW * S.mat('lm', x)[0] * x**p)
    I1 = integ(a0, min(r, a1), 4)
    I2 = integ(max(r, a0), a1, -1)
    k = 4 * math.pi * GN / 5
    Q = -k * (I1 / r**3 + r**2 * I2)
    Qp = -k * (-3 * I1 / r**4 + 2 * r * I2)
    drho = S.mat('lm', np.array(r))[0] if a0 < r < a1 else 0.0
    Qpp = 4 * math.pi * GN * drho - 2 * Qp / r + 6 * Q / r**2
    return Q, Qp, Qpp, drho


def coefs(M, omega):
    """coef[q, bk, tk]: angular integral of load integrand for background basis bk in
    (U0,dU0,V0,dV0,P0,dP0) and test kind tk in (Uv,Ud,Vv,Vd,Pv,Pd), at every Gauss point."""
    cache = M.setdefault('_coefs', {})   # kept on the mesh itself, never shared across meshes
    key = omega
    if key in cache:
        return cache[key]
    els = M['els']; t = S.GX
    rr, rho, kap, mu, gg, msk = [], [], [], [], [], []
    for e, (r0, r1, i) in enumerate(els):
        nm = S.REG[i][2]; h = r1 - r0
        rg = 0.5 * (r0 + r1) + 0.5 * h * t
        a, k, m = S.mat(nm, rg)
        insh = (nm == 'lm') and (r0 >= S.SHELL[0] / A - 1e-12) and (r1 <= S.SHELL[1] / A + 1e-12)
        rr.append(rg); rho.append(a); kap.append(k); mu.append(m); gg.append(S.gravity(i, rg))
        msk.append(np.full(5, 1.0 if insh else 0.0))
    rr, rho, kap, mu, gg, msk = map(np.concatenate, (rr, rho, kap, mu, gg, msk))
    QQ = np.array([Qall(x)[:3] for x in rr])
    nq = len(rr); coef = np.zeros((nq, 6, 6))
    ch = 4000
    for s0 in range(0, nq, ch):
        sl = slice(s0, min(nq, s0 + ch))
        r = rr[sl][:, None, None]; ro = rho[sl][:, None, None]; ka = kap[sl][:, None, None]
        m_ = mu[sl][:, None, None]; g = gg[sl][:, None, None]; sh = msk[sl][:, None, None]
        Q = QQ[sl, 0][:, None, None]; Qp = QQ[sl, 1][:, None, None]; Qpp = QQ[sl, 2][:, None, None]
        O = 0 * r * C
        drho = sh * ro * Z; dkap = sh * ka * Z; dmu = sh * m_ * Z
        gp = 4 * math.pi * GN * ro - 2 * g / r
        gradPhi0 = [g + O, O, O]
        H0 = [[gp + O, O, O], [O, g / r + O, O], [O, O, g / r + O]]
        gd = [Qp * Z + O, Q * Zt / r + O, O]
        Hd = grad(r, gd, [Qpp * Z + O, (Qp / r - Q / r**2) * Zt + O, O], [Qp * Zt + O, Q * Ztt / r + O, O], [O, O, O])
        gtide = [2 * r * Y + O, r * Yt + O, r * Yp_s + O]
        one = 1.0 + 0 * r
        def bg(bk):
            vals = [0 * r] * 6; vals[bk] = one
            u, udr, udt, udps = sph_field(vals[0], vals[1], vals[2], vals[3])
            gphi1 = [vals[5] * Y + O, vals[4] * Yt / r + O, vals[4] * Yp_s / r + O]
            return u, grad(r, u, udr, udt, udps), gphi1
        def tst(tk):
            vals = [0 * r] * 6; vals[tk] = one
            v, vdr, vdt, vdps = sph_field(vals[0], vals[1], vals[2], vals[3])
            gpsi = [vals[5] * Y + O, vals[4] * Yt / r + O, vals[4] * Yp_s / r + O]
            return v, grad(r, v, vdr, vdt, vdps), gpsi
        B = [bg(k) for k in range(6)]; T_ = [tst(k) for k in range(6)]
        for bk in range(6):
            u, Gu, gphi1 = B[bk]
            for tk in range(6):
                v, Gv, gpsi = T_[tk]
                val = (dkap * tr(Gu) * tr(Gv) + 2 * dmu * ddot_dev(Gu, Gv)
                       + drho * (vGw(u, H0, v) + 0.5 * (vGw(u, Gv, gradPhi0) + vGw(v, Gu, gradPhi0))
                                 - 0.5 * (dot(u, gradPhi0) * tr(Gv) + dot(v, gradPhi0) * tr(Gu)))
                       + drho * (dot(u, gpsi) + dot(v, gphi1))
                       + ro * (vGw(u, Hd, v) + 0.5 * (vGw(u, Gv, gd) + vGw(v, Gu, gd))
                               - 0.5 * (dot(u, gd) * tr(Gv) + dot(v, gd) * tr(Gu))))
                res = -val + omega**2 * drho * dot(u, v)
                coef[sl, bk, tk] = np.sum(WA * (res + O), axis=(1, 2))
    # tide forcing perturbation (independent of background): store separately
    ftide = np.zeros((nq, 6))
    for s0 in range(0, nq, ch):
        sl = slice(s0, min(nq, s0 + ch))
        r = rr[sl][:, None, None]; ro = rho[sl][:, None, None]; sh = msk[sl][:, None, None]
        O = 0 * r * C; one = 1.0 + 0 * r
        drho = sh * ro * Z
        gtide = [2 * r * Y + O, r * Yt + O, r * Yp_s + O]
        for tk in range(4):
            vals = [0 * r] * 4; vals[tk] = one
            v, _, _, _ = sph_field(*vals)
            ftide[sl, tk] = np.sum(WA * (drho * dot(v, gtide) + O), axis=(1, 2))
    cache[key] = (rr, coef, ftide)
    return cache[key]


def load(M, x0, omega=None):
    omega = S.OMEGA if omega is None else omega
    rr, coef, ftide = coefs(M, omega)
    nn, nv, vmap, els = M['nn'], M['nv'], M['vmap'], M['els']
    t = S.GX
    Nb = np.array([0.5 * t * (t - 1), 1 - t**2, 0.5 * t * (t + 1)]); dNb = np.array([t - 0.5, -2 * t, t + 0.5])
    ne = len(els)
    h = np.array([r1 - r0 for r0, r1, _ in els])
    ui = 2 * np.arange(ne)[:, None] + np.arange(3)[None, :]
    vi = nn + vmap; pi_ = nn + nv + ui
    def ev(idx, d):
        c = x0[idx]                                    # ne x 3
        if d:
            return (c @ dNb) * (2 / h)[:, None]
        return c @ Nb
    b = np.stack([ev(ui, 0), ev(ui, 1), ev(vi, 0), ev(vi, 1), ev(pi_, 0), ev(pi_, 1)], axis=-1).reshape(-1, 6)
    tc = np.einsum('qb,qbt->qt', b, coef) + ftide
    w = (0.5 * h[:, None] * S.GW[None, :]).reshape(-1) * rr**2
    tc = (tc * w[:, None]).reshape(ne, 5, 6)
    dN = dNb[None, :, :] * (2 / h)[:, None, None]       # ne x 3 x 5
    F = np.zeros(M['N'])
    for idx, kv, kd in ((ui, 0, 1), (vi, 2, 3), (pi_, 4, 5)):
        contrib = np.einsum('ek,jk->ej', tc[:, :, kv], Nb) + np.einsum('ek,ejk->ej', tc[:, :, kd], dN)
        np.add.at(F, idx.ravel(), contrib.ravel())
    return F

def hdiv(M, x):
    l2, dv = S.fluid_norms(M, x)
    return math.sqrt(l2.sum() + dv.sum()), math.sqrt(l2.sum())


def run(hmax):
    M = S.build(hmax); nn = M['nn']
    out = dict(hmax=hmax, J_quad=J_quad)
    x0 = S.solve(M, M['F'])
    F1 = load(M, x0)
    dx = S.solve(M, F1)
    out['K_free'] = dx[nn - 1]
    out['Hdiv_free'], out['L2_free'] = hdiv(M, dx)
    fb_f, fb_s = M['special'][('oc', 'dpp')]
    out['Vb_minus_free'] = dx[nn + fb_f]
    def kxi(xi):
        T = S.constraint(M, xi)
        x0x = S.solve(M, M['F'], T)
        dxx = S.solve(M, load(M, x0x), T)
        return dxx[nn - 1], dxx
    k0, _ = kxi(0.0); k1, _ = kxi(1.0)
    out['K_xi0'] = k0; out['K_xi1'] = k1; out['CS'] = k0 - k1
    # matching xi_h by secant on [1.225,1.227]
    xa, xb = 1.225, 1.227
    ka, _ = kxi(xa); kb, _ = kxi(xb)
    out['Kdiff_at_1.225'] = ka - out['K_free']; out['Kdiff_at_1.227'] = kb - out['K_free']
    for _ in range(3):
        xm = xa + (out['K_free'] - ka) * (xb - xa) / (kb - ka)
        km, dxm = kxi(xm)
        xa, ka, xb, kb = xb, kb, xm, km
    out['xi_h'] = xm; out['K_match_minus_free'] = km - out['K_free']
    out['Hdiv_match'], out['L2_match'] = hdiv(M, dxm)
    out['ratio_Hdiv'] = out['Hdiv_free'] / out['Hdiv_match']
    return out


if __name__ == '__main__':
    for h in [float(s) for s in sys.argv[1].split(',')]:
        r = run(h)
        print('---')
        for k, v in r.items():
            print(k, repr(v))
        sys.stdout.flush()
