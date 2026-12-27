"""Independent check of the fluid-slip end term (tidal-depth).
Radial FE (continuous quadratic, 5-pt Gauss) for the degree-2 tidal response of
isotropic PREM (ocean -> upper crust), with self-gravity and inertia (M2), fluid
outer core whose tangential endpoints at CMB/ICB are independent dofs.
Units: r/6371 km, rho/5515 kg/m^3, G = 3/(4 pi)  (so 4 pi G rho_bar / 3 = 1).
Forcing potential -r^2 Y22 (body force +grad(r^2 Y22)).
"""
import math, sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl

A = 6371.0
GREAL = float(sys.argv[2]) if len(sys.argv) > 2 else 6.6743e-11
WT = math.sqrt(4 * math.pi / 3 * GREAL * 5515.0)      # 1/T  (s^-1)
VEL = A * WT                                           # km/s per unit velocity
GN = 3 / (4 * math.pi)
OMEGA = 2 * math.pi / (12.4206012 * 3600) / WT
L = 6.0
SHELL = (3480 + 191.0, 3480 + 200.0)
J = -2.0 / 7.0 * math.sqrt(5 / (4 * math.pi))

REG = [(0, 1221.5, 'ic'), (1221.5, 3480, 'oc'), (3480, 3630, 'dpp'),
       (3630, SHELL[0], 'lm'), (SHELL[0], SHELL[1], 'lm'), (SHELL[1], 5600, 'lm'),
       (5600, 5701, 'lm2'), (5701, 5771, 'tz3'), (5771, 5971, 'tz2'),
       (5971, 6151, 'tz1'), (6151, 6291, 'lvz'), (6291, 6346.6, 'lid'),
       (6346.6, 6356, 'c2'), (6356, 6371, 'c1')]


def prem(name, x):
    P = np.polyval
    if name == 'ic':
        return 13.0885 - 8.8381 * x**2, 11.2622 - 6.3640 * x**2, 3.6678 - 4.4475 * x**2
    if name == 'oc':
        return (12.5815 - 1.2638 * x - 3.6426 * x**2 - 5.5281 * x**3,
                11.0487 - 4.0362 * x + 4.8023 * x**2 - 13.5732 * x**3, 0 * x)
    rl = 7.9565 - 6.4761 * x + 5.5283 * x**2 - 3.0807 * x**3
    if name == 'dpp':
        return (rl, 15.3891 - 5.3181 * x + 5.5242 * x**2 - 2.5514 * x**3,
                6.9254 + 1.4672 * x - 2.0834 * x**2 + 0.9783 * x**3)
    if name == 'lm':
        return (rl, 24.9520 - 40.4673 * x + 51.4832 * x**2 - 26.6419 * x**3,
                11.1671 - 13.7818 * x + 17.4575 * x**2 - 9.2777 * x**3)
    if name == 'lm2':
        return (rl, 29.2766 - 23.6027 * x + 5.5242 * x**2 - 2.5514 * x**3,
                22.3459 - 17.2473 * x - 2.0834 * x**2 + 0.9783 * x**3)
    if name == 'tz3':
        return 5.3197 - 1.4836 * x, 19.0957 - 9.8672 * x, 9.9839 - 4.9324 * x
    if name == 'tz2':
        return 11.2494 - 8.0298 * x, 39.7027 - 32.6166 * x, 22.3512 - 18.5856 * x
    if name == 'tz1':
        return 7.1089 - 3.8045 * x, 20.3926 - 12.2569 * x, 8.9496 - 4.4597 * x
    if name in ('lvz', 'lid'):
        return 2.6910 + 0.6924 * x, 4.1875 + 3.9382 * x, 2.1519 + 2.3481 * x
    if name == 'c2':
        return 2.9 + 0 * x, 6.8 + 0 * x, 3.9 + 0 * x
    if name == 'c1':
        return 2.6 + 0 * x, 5.8 + 0 * x, 3.2 + 0 * x


GX, GW = np.polynomial.legendre.leggauss(5)


def mat(name, r):           # r normalised
    rho, vp, vs = prem(name, r)
    rho = rho / 5.515; vp = vp / VEL; vs = vs / VEL
    mu = rho * vs**2
    return rho, rho * vp**2 - 4 / 3 * mu, mu


def mass_upto():            # cumulative int rho r^2 at region tops
    m, tops = 0.0, []
    for r0, r1, nm in REG:
        a0, a1 = r0 / A, r1 / A
        x = 0.5 * (a1 - a0) * GX + 0.5 * (a1 + a0)
        m += 0.5 * (a1 - a0) * np.sum(GW * mat(nm, x)[0] * x**2)
        tops.append(m)
    return tops


MTOP = mass_upto()


def gravity(ireg, r):
    r0 = REG[ireg][0] / A
    m0 = MTOP[ireg - 1] if ireg > 0 else 0.0
    out = np.empty_like(r)
    for k, rr in np.ndenumerate(r):
        x = 0.5 * (rr - r0) * GX + 0.5 * (rr + r0)
        out[k] = m0 + 0.5 * (rr - r0) * np.sum(GW * mat(REG[ireg][2], x)[0] * x**2)
    return 4 * math.pi * GN * out / r**2


def shell_I():
    a0, a1 = SHELL[0] / A, SHELL[1] / A
    x = 0.5 * (a1 - a0) * GX + 0.5 * (a1 + a0)
    return 0.5 * (a1 - a0) * np.sum(GW * mat('lm', x)[0] / x)


def Qstatic(r):             # dPhi0 = Q(r) Y20 below the shell, d rho = rho0 Y20 in shell
    return -(4 * math.pi * GN / 5) * r**2 * shell_I()


def build(hmax):
    els = []                 # (r0, r1, ireg)
    for i, (r0, r1, nm) in enumerate(REG):
        n = math.ceil((r1 - r0) / hmax - 1e-12)
        e = np.linspace(r0, r1, n + 1)
        els += [(e[k] / A, e[k + 1] / A, i) for k in range(n)]
    ne = len(els)
    nn = 2 * ne + 1
    # V dofs: new dof at start of region whose fluid flag differs from previous
    vmap = np.zeros((ne, 3), int); cnt = 0; prevfl = None; special = {}
    for e, (r0, r1, i) in enumerate(els):
        fl = REG[i][2] == 'oc'
        if e == 0:
            vmap[e, 0] = cnt; cnt += 1
        elif fl != prevfl:
            special[(REG[i - 1][2], REG[i][2])] = (vmap[e - 1, 2], cnt)
            vmap[e, 0] = cnt; cnt += 1
        else:
            vmap[e, 0] = vmap[e - 1, 2]
        vmap[e, 1] = cnt; vmap[e, 2] = cnt + 1; cnt += 2
        prevfl = fl
    nv = cnt
    # dof layout: U nodes [0,nn), V [nn, nn+nv), P [nn+nv, 2nn+nv)
    N = 2 * nn + nv
    rows, cols, vals = [], [], []
    F = np.zeros(N)
    t = GX
    Nb = np.array([0.5 * t * (t - 1), 1 - t**2, 0.5 * t * (t + 1)])      # 3 x 5
    dNb = np.array([t - 0.5, -2 * t, t + 0.5])
    for e, (r0, r1, i) in enumerate(els):
        h = r1 - r0
        r = 0.5 * (r0 + r1) + 0.5 * h * t
        w = 0.5 * h * GW * r**2
        rho, kap, mu = mat(REG[i][2], r)
        g = gravity(i, r)
        Nn = Nb; dN = dNb * 2 / h
        Z = np.zeros_like(Nn)
        # field rows: U, V, P blocks each 3 local; build B-operators (9 x 5) for quantities
        def blk(u, v, p):
            return np.vstack([u, v, p])
        U_ = blk(Nn, Z, Z); dU_ = blk(dN, Z, Z)
        V_ = blk(Z, Nn, Z); dV_ = blk(Z, dN, Z)
        P_ = blk(Z, Z, Nn); dP_ = blk(Z, Z, dN)
        q1 = dU_ + (2 * U_ - L * V_) / r
        q2 = 2 * dU_ - (2 * U_ - L * V_) / r
        q3 = dV_ - V_ / r + U_ / r
        q4 = V_ / r
        def sym(a, b, c):
            return (a * c * w) @ b.T
        Ke = (sym(q1, q1, kap) + sym(q2, q2, mu / 3) + sym(q3, q3, mu * L)
              + sym(q4, q4, mu * L * (L - 2))
              + sym(U_, U_, rho * (4 * math.pi * GN * rho - 4 * g / r))
              + sym(U_, V_, rho * g * L / r) + sym(V_, U_, rho * g * L / r)
              + sym(U_, dP_, rho) + sym(dP_, U_, rho)
              + sym(V_, P_, rho * L / r) + sym(P_, V_, rho * L / r)
              + sym(dP_, dP_, 1 / (4 * math.pi * GN) + 0 * r)
              + sym(P_, P_, L / (4 * math.pi * GN) / r**2)
              - OMEGA**2 * (sym(U_, U_, rho) + sym(V_, V_, rho * L)))
        Fe = (U_ * (rho * 2 * r) * w).sum(1) + (V_ * (rho * L * r) * w).sum(1)
        gd = np.concatenate([2 * e + np.arange(3), nn + vmap[e], nn + nv + 2 * e + np.arange(3)])
        rows.append(np.repeat(gd, 9)); cols.append(np.tile(gd, 9)); vals.append(Ke.ravel())
        np.add.at(F, gd, Fe)
    rows.append([N - 1]); cols.append([N - 1]); vals.append([(2 + 1) / (4 * math.pi * GN)])
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    # essential BC at centre: U, V(first dof), P of node 0
    fixed = [0, nn + vmap[0, 0], nn + nv]
    keep = np.setdiff1d(np.arange(N), fixed)
    return dict(els=els, nn=nn, nv=nv, N=N, K=K, F=F, keep=keep, vmap=vmap, special=special)


def refined(K, b, steps=3):
    """sparse LU solve followed by a few steps of iterative refinement."""
    lu = spl.splu(K)
    x = lu.solve(b)
    for _ in range(steps):
        x = x + lu.solve(b - K @ x)
    return x


def solve(M, rhs, T=None):
    keep = M['keep']
    K = M['K'][keep][:, keep]; b = rhs[keep]
    if T is not None:
        Tk = T[keep]
        nzc = np.unique(Tk.nonzero()[1]); Tk = Tk[:, nzc]
        x = Tk @ refined((Tk.T @ K @ Tk).tocsc(), Tk.T @ b)
    else:
        x = refined(K.tocsc(), b)
    out = np.zeros(M['N']); out[keep] = x
    return out


def constraint(M, xi):
    """V_fluid(b-) = xi V_solid(b+), V_fluid(c+) = xi V_solid(c-)."""
    nn = M['nn']; sp_ = M['special']
    sc, fc = sp_[('ic', 'oc')]       # solid dof (ic top), fluid dof (oc bottom)
    fb, sb = sp_[('oc', 'dpp')]      # fluid dof (oc top), solid dof (dpp bottom)
    N = M['N']; drop = {nn + fc: nn + sc, nn + fb: nn + sb}
    cols = [k for k in range(N) if k not in drop]
    idx = {k: j for j, k in enumerate(cols)}
    r, c, v = [], [], []
    for k in cols:
        r.append(k); c.append(idx[k]); v.append(1.0)
    for k, s in drop.items():
        r.append(k); c.append(idx[s]); v.append(xi)
    return sp.csr_matrix((v, (r, c)), shape=(N, len(cols)))


def fluid_norms(M, x):
    nn, nv = M['nn'], M['nv']
    els = M['els']; vmap = M['vmap']
    t = GX
    Nb = np.array([0.5 * t * (t - 1), 1 - t**2, 0.5 * t * (t + 1)]); dNb = np.array([t - 0.5, -2 * t, t + 0.5])
    l2 = []; dv = []
    for e, (r0, r1, i) in enumerate(els):
        if REG[i][2] != 'oc':
            continue
        h = r1 - r0; r = 0.5 * (r0 + r1) + 0.5 * h * t; w = 0.5 * h * GW * r**2
        U = x[2 * e + np.arange(3)] @ Nb; dU = x[2 * e + np.arange(3)] @ dNb * 2 / h
        V = x[nn + vmap[e]] @ Nb
        chi = dU + (2 * U - L * V) / r
        l2.append(np.sum(w * (U**2 + L * V**2))); dv.append(np.sum(w * chi**2))
    l2 = np.array(l2); dv = np.array(dv)
    return l2, dv


def run(hmax):
    M = build(hmax)
    nn, nv = M['nn'], M['nv']; vmap = M['vmap']; els = M['els']
    x0 = solve(M, M['F'])
    # node radii
    rn = np.zeros(nn)
    for e, (r0, r1, i) in enumerate(els):
        rn[2 * e:2 * e + 3] = [r0, 0.5 * (r0 + r1), r1]
    ib = int(np.argmin(abs(rn - 3480 / A))); ic = int(np.argmin(abs(rn - 1221.5 / A)))
    b, c = rn[ib], rn[ic]
    fc_s, fc_f = M['special'][('ic', 'oc')]; fb_f, fb_s = M['special'][('oc', 'dpp')]
    rhof_b = mat('oc', b)[0]; rhof_c = mat('oc', c)[0]
    Ub, Uc = x0[ib], x0[ic]
    ab = -1.5 * J * b * rhof_b * Ub * Qstatic(b)
    ac = +1.5 * J * c * rhof_c * Uc * Qstatic(c)
    Fend = np.zeros(M['N']); Fend[nn + fb_f] = ab; Fend[nn + fc_f] = ac
    dx = solve(M, Fend)
    l2, dv = fluid_norms(M, dx)
    hoc = (3480 - 1221.5) / math.ceil((3480 - 1221.5) / hmax - 1e-12)
    # adjoint for surface U(1)
    e1 = np.zeros(M['N']); e1[nn - 1] = 1.0
    W = solve(M, e1)
    Kfree = Fend @ W
    res = dict(hmax=hmax, hoc_km=hoc, U1=x0[nn - 1], k2=-x0[-1], Ub=Ub, Uc=Uc, Qb=Qstatic(b), Qc=Qstatic(c),
               alpha_b=ab, alpha_c=ac, Vb_minus=dx[nn + fb_f], Vc_plus=dx[nn + fc_f],
               L2F=math.sqrt(l2.sum()), L2top4=math.sqrt(l2[-4:].sum()), frac4=l2[-4:].sum() / l2.sum(),
               HdivF=math.sqrt(l2.sum() + dv.sum()), sqrth_L2=math.sqrt(hoc / A) * math.sqrt(l2.sum()),
               Wf_b=W[nn + fb_f], Ws_b=W[nn + fb_s], Wf_c=W[nn + fc_f], Ws_c=W[nn + fc_s], Kend_free=Kfree)
    # node ratios along fluid top: V dofs going inward from b-
    e_top = max(e for e, (r0, r1, i) in enumerate(els) if REG[i][2] == 'oc')
    seq = []
    for e in range(e_top, e_top - 6, -1):
        seq += [dx[nn + vmap[e, 2]], dx[nn + vmap[e, 1]]]
    res['Vratios'] = [seq[k + 1] / seq[k] for k in range(8)]
    # full end functional: c[U0 V_v(trace) + V0(trace) U_v] at b- (and minus at c+)
    cb = -1.5 * J * b * rhof_b * Qstatic(b); cc = -1.5 * J * c * rhof_c * Qstatic(c)
    def Lend(u0):
        Fe_ = np.zeros(M['N'])
        Fe_[nn + fb_f] += cb * u0[ib]; Fe_[ib] += cb * u0[nn + fb_f]
        Fe_[nn + fc_f] -= cc * u0[ic]; Fe_[ic] -= cc * u0[nn + fc_f]
        return Fe_
    F2 = Lend(x0)
    res.update(V0f_b=x0[nn + fb_f], V0s_b=x0[nn + fb_s], V0f_c=x0[nn + fc_f], V0s_c=x0[nn + fc_s],
               WU_b=W[ib], WU_c=W[ic], K2_free=F2 @ W)
    dx2 = solve(M, F2); l2b, dvb = fluid_norms(M, dx2)
    res.update(Vb_minus_2=dx2[nn + fb_f], L2F_2=math.sqrt(l2b.sum()), L2top4_2=math.sqrt(l2b[-4:].sum()),
               frac4_2=l2b[-4:].sum() / l2b.sum(), HdivF_2=math.sqrt(l2b.sum() + dvb.sum()),
               sqrth_L2_2=math.sqrt(hoc / A) * math.sqrt(l2b.sum()))
    # vertex-to-vertex ratios
    vv = seq[0::2]
    res['vertex_ratios'] = [vv[k + 1] / vv[k] for k in range(len(vv) - 1)]
    # xi-constrained: re-solve forward and adjoint in constrained space
    Ks1, Ks2 = [], []
    for xi in (0.0, 1.0, 2.0):
        T = constraint(M, xi)
        x0x = solve(M, M['F'], T)
        Wx = solve(M, e1, T)
        Ks1.append(Fend @ Wx); Ks2.append(Lend(x0x) @ Wx)
    res['K1_xi'] = Ks1; res['K2_xi'] = Ks2
    res['CS_1'] = -(Ks1[1] - Ks1[0]); res['CS_2'] = -(Ks2[1] - Ks2[0])
    res['lin_check_2'] = Ks2[2] - 2 * Ks2[1] + Ks2[0]
    res['xi_star_2'] = (res['K2_free'] - Ks2[0]) / (Ks2[1] - Ks2[0])
    res['Kfree_minus_K0_2'] = res['K2_free'] - Ks2[0]
    return res


if __name__ == '__main__':
    hs = [float(s) for s in sys.argv[1].split(',')]
    print('GREAL', GREAL, 'omega_norm', OMEGA, 'vel_unit', VEL, 'J', J, 'shell_I', shell_I())
    for h in hs:
        r = run(h)
        print('---')
        for k, v in r.items():
            print(k, v)
        sys.stdout.flush()
