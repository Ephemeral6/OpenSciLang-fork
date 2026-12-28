"""Degree-s fixed-velocity density response of the m=0 singlet (my own derivation):
 2V = int[kappa (div s)^2 + 2 mu d:d + rho(s.H0.s - grad phi0 . w) + rho s.grad phi1] dV,
 w = s(div s) - (s.grad)s, H0 = grad grad phi0;  2T = int rho s.s dV.
 delta rho = rho a(r) Y_s0, delta kappa = kappa a Y_s0, delta mu = mu a Y_s0 (mantle only),
 delta phi0 = Phi(r) Y_s0 from Poisson; delta(2V) varies rho (incl. 2 rho s.grad phi1) and phi0.
 domega = (d2V - om^2 d2T) / (2 om 2T - d(2V)/d om);  B = dnu / int Y_l0^2 Y_s0 dOmega.
"""
import numpy as np
from numpy.polynomial import legendre as Lg
from nm import RE, RC, TU, material, prem, FLUID

def ylm0(l, mu):
    c = np.zeros(l + 1); c[l] = 1.0
    Pl = Lg.legval(mu, c); d1 = Lg.legval(mu, Lg.legder(c)); d2 = Lg.legval(mu, Lg.legder(c, 2))
    nrm = np.sqrt((2 * l + 1) / (4 * np.pi))
    st = np.sqrt(1 - mu**2)
    Y = nrm * Pl; Yt = -nrm * st * d1; Ytt = nrm * ((1 - mu**2) * d2 - mu * d1); cotYt = -nrm * mu * d1
    return Y, Yt, Ytt, cotYt

def response(m, x, l, om, s, d_list, nth=64, nq=12, fixed_moduli=False):
    k2 = l * (l + 1.0)
    mu, wmu = Lg.leggauss(nth); wth = 2 * np.pi * wmu
    Y, Yt, Ytt, cotYt = ylm0(l, mu)
    Ys, Yst, Ystt, _ = ylm0(s, mu)
    gaunt = np.sum(wth * Y**2 * Ys)
    xg, wg = Lg.leggauss(nq)
    # gather radial quadrature data
    R, W, E, REG = [], [], [], []
    for e, (a, b, reg) in enumerate(m.els):
        R.append(0.5 * (a + b) + 0.5 * (b - a) * xg); W.append(0.5 * (b - a) * wg / RE)
        E.append(np.full(nq, e)); REG.append(np.full(nq, reg))
    R = np.concatenate(R); W = np.concatenate(W); E = np.concatenate(E); REG = np.concatenate(REG)
    r = R / RE
    F = np.zeros((6, len(R))); rho = np.zeros(len(R)); g = np.zeros(len(R)); kap = np.zeros(len(R)); muu = np.zeros(len(R))
    for e, (a, b, reg) in enumerate(m.els):
        sel = E == e
        f = m.fields(x, e, xg); F[:, sel] = np.array(f)
        mat = material(R[sel], reg, om, m.scale)
        rho[sel] = mat['rho']; g[sel] = m.grav(e, R[sel])
        kap[sel] = mat['C'] - 4 / 3 * mat['L']; muu[sel] = mat['L']   # isotropic where used
    U, Up, V, Vp, P, Pp = F
    T2 = np.sum(W * r**2 * rho * (U**2 + k2 * V**2))
    # dispersion derivative of 2V
    K, dK = m.last['K'], m.last['dK']
    dV2dlnw = x @ (dK @ x)
    V2 = x @ (K @ x); Tm = x @ (m.last['M'] @ x)
    # (r,theta) fields, shape (nr, nth)
    Uc, Upc, Vc, Vpc, Pc, Ppc, rc = [q[:, None] for q in (U, Up, V, Vp, P, Pp, r)]
    sr = Uc * Y; st = Vc * Yt
    div = (Upc + 2 * Uc / rc) * Y + Vc * (Ytt + cotYt) / rc
    err = Upc * Y; ett = (Uc * Y + Vc * Ytt) / rc; epp = (Uc * Y + Vc * cotYt) / rc
    ert = 0.5 * (Vpc - Vc / rc + Uc / rc) * Yt
    dd = err**2 + ett**2 + epp**2 + 2 * ert**2 - div**2 / 3
    wr = sr * div - (sr * Upc * Y + st / rc * Uc * Yt - st**2 / rc)
    wt = st * div - (sr * Vpc * Yt + st / rc * Vc * Ytt + st * sr / rc)
    gc = g[:, None]; rhoc = rho[:, None]
    gp = 4 * rhoc - 2 * gc / rc
    sHs0 = gp * sr**2 + gc / rc * st**2
    sgp1 = sr * Ppc * Y + st * Pc * Yt / rc
    ss = sr**2 + st**2
    mantle = (REG >= 2) & (REG <= 9)
    out = {'gaunt': gaunt, 'T2': T2, 'V2_over_T2': V2 / Tm, 'om2': om**2, 'dV2dlnw': dV2dlnw}
    for d in d_list:
        a_r = ((R >= RC - 1e-9) & (R <= RC + d + 1e-9) & mantle).astype(float)
        # Phi from Green's function, nondim (4 pi G = 4): Phi'' + 2Phi'/r - s(s+1)Phi/r^2 = 4 rho a
        src = rho * a_r
        I1 = np.zeros(len(R)); I2 = np.zeros(len(R))
        # exact partial integrals using the radial quadrature grouped by element
        cum1 = 0.0; seg1 = []
        tot2 = np.sum(W * src * r**(1 - s))
        # partial integrals inside elements via sub-quadrature
        xs, ws = Lg.leggauss(nq)
        c1 = 0.0; c2 = tot2
        for e, (a, b, reg) in enumerate(m.els):
            sel = np.where(E == e)[0]
            inlay = (a >= RC - 1e-9) and (b <= RC + d + 1e-9) and (2 <= reg <= 9)
            if inlay:
                for i in sel:
                    rr = 0.5 * (a + R[i]) + 0.5 * (R[i] - a) * xs
                    rhor = m.rho_at(rr, reg); wr_ = 0.5 * (R[i] - a) * ws / RE; x_ = rr / RE
                    I1[i] = c1 + np.sum(wr_ * rhor * x_**(s + 2))
                    I2[i] = c2 - np.sum(wr_ * rhor * x_**(1 - s))
                ee = np.sum(W[sel] * src[sel] * r[sel]**(s + 2)); c1 += ee
                c2 -= np.sum(W[sel] * src[sel] * r[sel]**(1 - s))
            else:
                I1[sel] = c1; I2[sel] = c2
        cst = -4.0 / (2 * s + 1)
        Phi = cst * (r**(-s - 1) * I1 + r**s * I2)
        Phip = cst * (-(s + 1) * r**(-s - 2) * I1 + s * r**(s - 1) * I2)
        Phipp = 4 * src + s * (s + 1) * Phi / r**2 - 2 * Phip / r
        Fc, Fpc, Fppc = Phi[:, None], Phip[:, None], Phipp[:, None]
        Hrr = Fppc * Ys; Hrt = (Fpc / rc - Fc / rc**2) * Yst; Htt = Fc * Ystt / rc**2 + Fpc * Ys / rc
        sHs1 = sr**2 * Hrr + 2 * sr * st * Hrt + st**2 * Htt
        gw1 = Fpc * Ys * wr + Fc * Yst / rc * wt
        ac = a_r[:, None]
        el = 0 if fixed_moduli else ac * Ys * (kap[:, None] * div**2 + 2 * muu[:, None] * dd)
        dV = el + rhoc * ac * Ys * (sHs0 - gc * wr + 2 * sgp1) + rhoc * (sHs1 - gw1)
        dT = rhoc * ac * Ys * ss
        dV2 = np.sum(W * r**2 * (dV @ wth)); dT2 = np.sum(W * r**2 * (dT @ wth))
        num = dV2 - om**2 * dT2
        dom_frozen = num / (2 * om * T2)
        dom_disp = num / (2 * om * T2 - dV2dlnw / om)
        conv = 1e6 / (2 * np.pi * TU) / gaunt
        out[d] = {'B_frozen': dom_frozen * conv, 'B_disp': dom_disp * conv,
                  'parts': {'dV2': dV2 / (2 * om * T2) * conv, 'dT2': -om**2 * dT2 / (2 * om * T2) * conv}}
    return out
