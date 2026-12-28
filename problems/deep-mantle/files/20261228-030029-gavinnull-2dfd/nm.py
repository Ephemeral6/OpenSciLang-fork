"""Independent spheroidal normal-mode solver (radial FEM, full self-gravitation) for PREM
and first-order degree-s splitting kernels (rho at fixed velocity, VS, VP).
Written for OpenSciLang verification v84452e. Nondimensional units: R=6371 km,
rho0=5515 kg/m3, time 1/sqrt(pi*G*rho0)."""
import os
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh, solve

G_SI = float(os.environ.get('NM_G', '6.6723e-11'))
RE = 6371.0e3
RHO0 = 5515.0
T0 = 1.0 / np.sqrt(np.pi * G_SI * RHO0)
V0 = RE / T0
GN = 1.0 / np.pi  # nondimensional G

# ---------------- PREM (Dziewonski & Anderson 1981, Table I), 1 s reference -------------
DISC = [0.0, 1221.5, 3480.0, 3630.0, 5600.0, 5701.0, 5771.0, 5971.0, 6151.0, 6291.0,
        6346.6, 6356.0, 6368.0, 6371.0]


def prem_region(rkm_mid):
    return int(np.searchsorted(DISC, rkm_mid)) - 1


def prem(rkm, reg, iso=False, ocean=True):
    """returns rho(g/cc), vpv, vph, vsv, vsh (km/s), eta, Qmu, Qkappa for region index reg."""
    x = rkm / 6371.0
    one = np.ones_like(x)
    Qk = 57823.0 * one
    if reg == 0:
        rho = 13.0885 - 8.8381 * x**2; vp = 11.2622 - 6.3640 * x**2; vs = 3.6678 - 4.4475 * x**2
        Qm = 84.6 * one; Qk = 1327.7 * one
    elif reg == 1:
        rho = 12.5815 - 1.2638 * x - 3.6426 * x**2 - 5.5281 * x**3
        vp = 11.0487 - 4.0362 * x + 4.8023 * x**2 - 13.5732 * x**3; vs = 0 * x; Qm = np.inf * one
    elif reg in (2, 3, 4):
        rho = 7.9565 - 6.4761 * x + 5.5283 * x**2 - 3.0807 * x**3; Qm = 312.0 * one
        if reg == 2:
            vp = 15.3891 - 5.3181 * x + 5.5242 * x**2 - 2.5514 * x**3
            vs = 6.9254 + 1.4672 * x - 2.0834 * x**2 + 0.9783 * x**3
        elif reg == 3:
            vp = 24.9520 - 40.4673 * x + 51.4832 * x**2 - 26.6419 * x**3
            vs = 11.1671 - 13.7818 * x + 17.4575 * x**2 - 9.2777 * x**3
        else:
            vp = 29.2766 - 23.6027 * x + 5.5242 * x**2 - 2.5514 * x**3
            vs = 22.3459 - 17.2473 * x - 2.0834 * x**2 + 0.9783 * x**3
    elif reg == 5:
        rho = 5.3197 - 1.4836 * x; vp = 19.0957 - 9.8672 * x; vs = 9.9839 - 4.9324 * x; Qm = 143.0 * one
    elif reg == 6:
        rho = 11.2494 - 8.0298 * x; vp = 39.7027 - 32.6166 * x; vs = 22.3512 - 18.5856 * x; Qm = 143.0 * one
    elif reg == 7:
        rho = 7.1089 - 3.8045 * x; vp = 20.3926 - 12.2569 * x; vs = 8.9496 - 4.4597 * x; Qm = 143.0 * one
    elif reg in (8, 9):
        rho = 2.6910 + 0.6924 * x; Qm = (80.0 if reg == 8 else 600.0) * one
        if iso:
            vp = 4.1875 + 3.9382 * x; vs = 2.1519 + 2.3481 * x
        else:
            vpv = 0.8317 + 7.2180 * x; vph = 3.5908 + 4.6172 * x
            vsv = 5.8582 - 1.4678 * x; vsh = -1.0839 + 5.7176 * x; eta = 3.3687 - 2.4778 * x
            return rho, vpv, vph, vsv, vsh, eta, Qm, Qk
    elif reg == 10:
        rho = 2.9 * one; vp = 6.8 * one; vs = 3.9 * one; Qm = 600.0 * one
    elif reg == 11:
        rho = 2.6 * one; vp = 5.8 * one; vs = 3.2 * one; Qm = 600.0 * one
    elif reg == 12:
        if ocean:
            rho = 1.02 * one; vp = 1.45 * one; vs = 0 * x; Qm = np.inf * one
        else:
            rho = 2.6 * one; vp = 5.8 * one; vs = 3.2 * one; Qm = 600.0 * one
    return rho, vp, vp, vs, vs, one, Qm, Qk


def moduli(rkm, reg, f_hz, iso=False, ocean=True, disp=True):
    """Return nondimensional rho, A, C, F, L, N, kappa_eq, mu_eq, vp_eq^2 at frequency f (log dispersion)."""
    rho, vpv, vph, vsv, vsh, eta, Qm, Qk = prem(rkm, reg, iso, ocean)
    if disp:
        lf = np.log(f_hz / 1.0)

        def qa(vs, vp):
            with np.errstate(divide='ignore', invalid='ignore'):
                e = 4.0 / 3.0 * (vs / vp) ** 2
                inv = e / Qm + (1 - e) / Qk
            return inv
        fs = 1 + lf / (np.pi * Qm)
        vsv = vsv * fs; vsh = vsh * fs
        vpv = vpv * (1 + lf * qa(vsv, vpv) / np.pi); vph = vph * (1 + lf * qa(vsh, vph) / np.pi)
    r = rho * 1000.0 / RHO0
    s = 1000.0 / V0
    A = r * (vph * s) ** 2; C = r * (vpv * s) ** 2; L = r * (vsv * s) ** 2; N = r * (vsh * s) ** 2
    F = eta * (A - 2 * L)
    # Voigt equivalent isotropic
    kap = (4 * A + C + 4 * F - 4 * N) / 9.0
    mu = (A + C - 2 * F + 5 * N + 6 * L) / 15.0
    return r, A, C, F, L, N, kap, mu


# ---------------- mesh ----------------

def make_mesh(h_far=20.0, h_near=8.0, near=(3080.0, 4180.0), extra=()):
    brk = sorted(set(DISC + list(extra)))
    els = []
    for a, b in zip(brk[:-1], brk[1:]):
        mid = 0.5 * (a + b)
        h = h_near if near[0] <= mid <= near[1] else h_far
        n = max(1, int(np.ceil((b - a) / h)))
        e = np.linspace(a, b, n + 1)
        for i in range(n):
            els.append((e[i], e[i + 1], prem_region(0.5 * (e[i] + e[i + 1]))))
    return els


def gll(p):
    from numpy.polynomial.legendre import Legendre
    if p == 1:
        return np.array([-1.0, 1.0])
    Pp = Legendre.basis(p).deriv()
    x = np.sort(np.concatenate([[-1.0], np.real(Pp.roots()), [1.0]]))
    return x


def lagrange(nodes, x):
    n = len(nodes)
    Lv = np.ones((n, len(x))); dL = np.zeros((n, len(x)))
    for a in range(n):
        for b in range(n):
            if b == a:
                continue
            Lv[a] *= (x - nodes[b]) / (nodes[a] - nodes[b])
        for c in range(n):
            if c == a:
                continue
            t = np.ones(len(x)) / (nodes[a] - nodes[c])
            for b in range(n):
                if b == a or b == c:
                    continue
                t = t * (x - nodes[b]) / (nodes[a] - nodes[b])
            dL[a] += t
    return Lv, dL


class Model:
    def __init__(self, f_hz, iso=False, ocean=True, p=5, nq=None, mesh_kw=None, disp=True, grav='B', pert=None):
        self.iso, self.ocean, self.p, self.grav = iso, ocean, p, grav
        nq = nq or p + 4
        self.els = make_mesh(**(mesh_kw or {}))
        xg, wg = leggauss(nq)
        self.xg, self.wg = xg, wg
        self.nodes = gll(p)
        self.Lq, self.dLq = lagrange(self.nodes, xg)
        rq, wq, regs = [], [], []
        for (a, b, reg) in self.els:
            rq.append(0.5 * (a + b) + 0.5 * (b - a) * xg)
            wq.append(0.5 * (b - a) * wg)
            regs.append(reg)
        self.rq_km = np.array(rq); self.wq_km = np.array(wq); self.regs = regs
        self.rq = self.rq_km / 6371.0; self.wq = self.wq_km / 6371.0
        ne = len(self.els)
        props = np.zeros((8, ne, nq))
        for e in range(ne):
            props[:, e] = moduli(self.rq_km[e], self.regs[e], f_hz, iso, ocean, disp)
        if pert is not None:
            r1, r2, kind, eps = pert
            for e in range(ne):
                m = (self.rq_km[e] > r1) & (self.rq_km[e] < r2)
                rho, A, C, F, L, N, kap, mu = props[:, e]
                if kind == 'rho':
                    props[:, e, m] *= (1 + eps)
                else:
                    if kind == 'vs':
                        mu2 = mu * (1 + eps) ** 2; kap2 = kap - 4.0 / 3.0 * (mu2 - mu)
                    else:
                        mu2 = mu.copy(); kap2 = kap + (kap + 4.0 / 3.0 * mu) * ((1 + eps) ** 2 - 1)
                    new = [rho, kap2 + 4 / 3 * mu2, kap2 + 4 / 3 * mu2, kap2 - 2 / 3 * mu2, mu2, mu2, kap2, mu2]
                    for i in range(8):
                        props[i, e, m] = new[i][m]
        self.rho, self.A, self.C, self.F, self.L, self.N, self.kap, self.mu = props
        self.fluid = np.array([self.mu[e].max() == 0 for e in range(ne)])
        self._gravity()

    def _gravity(self):
        # mass inside each quad point: integrate rho r^2 exactly with Gauss on sub-intervals
        ne, nq = self.rq.shape
        xg, wg = self.xg, self.wg
        m_el = np.zeros(ne)
        for e, (a, b, reg) in enumerate(self.els):
            m_el[e] = np.sum(self.wq[e] * self.rho[e] * self.rq[e] ** 2)
        m_cum = np.concatenate([[0.0], np.cumsum(m_el)])
        g = np.zeros((ne, nq))
        for e, (a, b, reg) in enumerate(self.els):
            for q in range(nq):
                r1 = self.rq_km[e, q]
                rs = 0.5 * (a + r1) + 0.5 * (r1 - a) * xg
                ws = 0.5 * (r1 - a) * wg / 6371.0
                rho_s = moduli(rs, reg, 1.0, self.iso, self.ocean, False)[0]
                m = m_cum[e] + np.sum(ws * rho_s * (rs / 6371.0) ** 2)
                g[e, q] = 4 * np.pi * GN * m / self.rq[e, q] ** 2
        self.g = g
        self.Mtot = m_cum[-1]

    def dofmap(self):
        """Global numbering: U, P continuous everywhere; V continuous except at fluid-solid interfaces."""
        ne, p = len(self.els), self.p
        nU = ne * p + 1
        Umap = np.array([[e * p + a for a in range(p + 1)] for e in range(ne)])
        Vmap = np.zeros((ne, p + 1), int)
        c = 0
        for e in range(ne):
            if e > 0 and self.fluid[e] != self.fluid[e - 1]:
                c += 1  # break: new node for left end
            for a in range(p + 1):
                Vmap[e, a] = c + a
            c += p
        nV = c + 1
        return Umap, Vmap, nU, nV

    def assemble(self, l):
        k = np.sqrt(l * (l + 1.0)); k2 = k * k
        Umap, Vmap, nU, nV = self.dofmap()
        nu = nU + nV
        K = np.zeros((nu, nu)); M = np.zeros((nu, nu)); B = np.zeros((nu, nU)); Gm = np.zeros((nU, nU))
        p1 = self.p + 1
        for e, (a, b, reg) in enumerate(self.els):
            J = (b - a) / 6371.0 / 2.0
            r = self.rq[e]; w = self.wq[e]
            Lq = self.Lq; dLq = self.dLq / J
            rho, A, C, F, L, N = self.rho[e], self.A[e], self.C[e], self.F[e], self.L[e], self.N[e]
            g = self.g[e]
            iu = Umap[e]; iv = nU + Vmap[e]; idx = np.concatenate([iu, iv])
            Z = np.zeros_like(Lq)
            # vectors over [U(p1), V(p1)] x quad
            av = np.vstack([r * dLq, Z])
            bv = np.vstack([2 * Lq, -k * Lq])
            cv = np.vstack([k * Lq, r * dLq - Lq])
            dv = np.vstack([Z, Lq])
            Ke = (np.einsum('aq,bq,q->ab', av, av, w * C)
                  + np.einsum('aq,bq,q->ab', av, bv, w * F) + np.einsum('aq,bq,q->ab', bv, av, w * F)
                  + np.einsum('aq,bq,q->ab', bv, bv, w * (A - N))
                  + np.einsum('aq,bq,q->ab', cv, cv, w * L)
                  + np.einsum('aq,bq,q->ab', dv, dv, w * N * (k2 - 2)))
            # gravity (version B): rho[(4 pi G rho r^2 - 4 g r) U^2 + 2 k g r U V]
            if self.grav == 'B':
                uu = np.einsum('aq,bq,q->ab', Lq, Lq, w * rho * (4 * np.pi * GN * rho * r**2 - 4 * g * r))
                uv = np.einsum('aq,bq,q->ab', Lq, Lq, w * rho * k * g * r)
            else:  # version A (negative control): rho[4 pi G rho U^2 + 2 g (V^2 - k U V)/r] r^2
                uu = np.einsum('aq,bq,q->ab', Lq, Lq, w * rho * 4 * np.pi * GN * rho * r**2)
                uv = np.einsum('aq,bq,q->ab', Lq, Lq, -w * rho * k * g * r)
                Ke[p1:, p1:] += np.einsum('aq,bq,q->ab', Lq, Lq, w * rho * 2 * g * r)
            Ke[:p1, :p1] += uu
            Ke[:p1, p1:] += uv; Ke[p1:, :p1] += uv.T
            Me = np.zeros((2 * p1, 2 * p1))
            mm = np.einsum('aq,bq,q->ab', Lq, Lq, w * rho * r**2)
            Me[:p1, :p1] = mm; Me[p1:, p1:] = mm
            K[np.ix_(idx, idx)] += Ke; M[np.ix_(idx, idx)] += Me
            # coupling 2 rho (r^2 U P' + k r V P)
            Be = np.vstack([np.einsum('aq,bq,q->ab', Lq, dLq, w * rho * r**2),
                            np.einsum('aq,bq,q->ab', Lq, Lq, w * rho * k * r)])
            B[np.ix_(idx, iu)] += Be
            Ge = (np.einsum('aq,bq,q->ab', dLq, dLq, w * r**2) + k2 * np.einsum('aq,bq,q->ab', Lq, Lq, w)) / (4 * np.pi * GN)
            Gm[np.ix_(iu, iu)] += Ge
        Gm[nU - 1, nU - 1] += (l + 1) * 1.0 / (4 * np.pi * GN)
        # Dirichlet at r=0: U, V, P = 0 (l>=2); node 0 for U,P and V
        keep_u = np.ones(nu, bool); keep_u[0] = False; keep_u[nU + 0] = False
        keep_p = np.ones(nU, bool); keep_p[0] = False
        self.maps = (Umap, Vmap, nU, nV, keep_u, keep_p)
        K = K[np.ix_(keep_u, keep_u)]; M = M[np.ix_(keep_u, keep_u)]
        B = B[np.ix_(keep_u, keep_p)]; Gm = Gm[np.ix_(keep_p, keep_p)]
        return K, M, B, Gm

    def solve(self, l, f_lo, f_hi):
        """eigenpairs with f (Hz) in [f_lo, f_hi]."""
        K, M, B, Gm = self.assemble(l)
        X = solve(Gm, B.T, assume_a='pos')
        Keff = K - B @ X
        Keff = 0.5 * (Keff + Keff.T)
        w2 = lambda f: (2 * np.pi * f * T0) ** 2
        vals, vecs = eigh(Keff, M, subset_by_value=(w2(f_lo), w2(f_hi)))
        P = -X @ vecs
        out = []
        for i in range(len(vals)):
            out.append((np.sqrt(vals[i]) / T0 / (2 * np.pi), vecs[:, i], P[:, i]))
        return out

    def fields(self, l, vec, Pv):
        """U, V, P and r-derivatives at quad points."""
        Umap, Vmap, nU, nV, keep_u, keep_p = self.maps
        full = np.zeros(nU + nV); full[keep_u] = vec
        Pf = np.zeros(nU); Pf[keep_p] = Pv
        ne = len(self.els)
        out = {k_: np.zeros_like(self.rq) for k_ in ('U', 'dU', 'V', 'dV', 'P', 'dP')}
        for e, (a, b, reg) in enumerate(self.els):
            J = (b - a) / 6371.0 / 2.0
            ue = full[Umap[e]]; ve = full[nU + Vmap[e]]; pe = Pf[Umap[e]]
            out['U'][e] = ue @ self.Lq; out['dU'][e] = ue @ self.dLq / J
            out['V'][e] = ve @ self.Lq; out['dV'][e] = ve @ self.dLq / J
            out['P'][e] = pe @ self.Lq; out['dP'][e] = pe @ self.dLq / J
        T = np.sum(self.wq * self.rho * (out['U'] ** 2 + out['V'] ** 2) * self.rq ** 2)
        for k_ in out:
            out[k_] /= np.sqrt(T)
        return out


# ---------------- kernels ----------------

def ylm0(l, x):
    """Y_l0, dY/dtheta, d2Y/dtheta2 as functions of x=cos(theta) (orthonormal)."""
    from scipy.special import eval_legendre
    from numpy.polynomial import legendre as Lg
    c = np.zeros(l + 1); c[l] = 1.0
    P = Lg.legval(x, c); dP = Lg.legval(x, Lg.legder(c)); d2P = Lg.legval(x, Lg.legder(c, 2))
    nrm = np.sqrt((2 * l + 1) / (4 * np.pi))
    st2 = 1 - x**2
    Y = nrm * P
    Yt = -nrm * np.sqrt(st2) * dP           # dY/dtheta (sin theta >= 0)
    Ytt = nrm * (st2 * d2P - x * dP)       # d2Y/dtheta2
    return Y, Yt, Ytt


def kernels(mod, l, f_hz, fld, s=2, nth=None):
    """Return dict of kernels (uHz per unit fractional perturbation per km) at quad points:
    'rho' (fixed velocities, incl. self-gravity), 'vs', 'vp'. s-th degree zonal perturbation, m=0 singlet."""
    k = np.sqrt(l * (l + 1.0))
    nth = nth or (l + s + 8)
    xg, wg = leggauss(nth)
    Y, Yt, Ytt = ylm0(l, xg)
    if s == 0:
        Z = np.full_like(xg, 1.0 / np.sqrt(4 * np.pi)); Zt = 0 * xg; Ztt = 0 * xg
    else:
        Z, Zt, Ztt = ylm0(s, xg)
    dOm = 2 * np.pi * wg  # dOmega = 2 pi dx
    st = np.sqrt(1 - xg**2); ct = xg
    cot = ct / st
    gaunt = np.sum(dOm * Y * Y * Z)
    om = 2 * np.pi * f_hz * T0
    r = mod.rq[..., None]
    U, dU, V, dV, P, dP = [fld[n][..., None] for n in ('U', 'dU', 'V', 'dV', 'P', 'dP')]
    sr = U * Y; sth = V / k * Yt
    dsr_dr = dU * Y; dsth_dr = dV / k * Yt
    dsr_dth = U * Yt; dsth_dth = V / k * Ytt
    err = dsr_dr
    ett = (dsth_dth + sr) / r
    epp = (sr + cot * sth) / r
    ert = 0.5 * (dsth_dr - sth / r + dsr_dth / r)
    div = err + ett + epp
    A, C, F, L, N, kap, mu, rho = [getattr(mod, n)[..., None] for n in ('A', 'C', 'F', 'L', 'N', 'kap', 'mu', 'rho')]
    g = mod.g[..., None]
    # TI elastic energy density (radial symmetry axis)
    Eel = A * (ett + epp) ** 2 + C * err**2 + 2 * F * err * (ett + epp) + 4 * L * ert**2 - 4 * N * ett * epp
    dd = err**2 + ett**2 + epp**2 + 2 * ert**2 - div**2 / 3.0
    S2 = sr**2 + sth**2
    gphi1 = sr * dP * Y + sth * P * Yt / r
    gdot = 4 * np.pi * GN * rho - 2 * g / r
    H0 = gdot * sr**2 + g / r * sth**2
    sgrad_sr = sr * dsr_dr + sth / r * dsr_dth
    PS0 = g * sr * div - g * (sgrad_sr - sth**2 / r)
    loc = Eel + rho * (2 * gphi1 + H0 - PS0 - om**2 * S2)  # per unit delta ln rho, times Z
    fac = 1.0 / (2 * om) / (2 * np.pi * T0) * 1e6 / gaunt  # nondim delta(omega^2) -> uHz, per gaunt
    wr = mod.rq ** 2
    K_loc = np.sum(loc * Z * dOm, axis=-1) * wr * fac
    # nonlocal: delta phi0 = Phi(r) Z(theta), Phi from delta rho = rho f Z
    # integrand linear in Phi, Phi', Phi'': coefficients a0, a1, a2 (after angular integration)
    # s.H.s with H_rr = Phi'' Z, H_rt = (Phi'/r - Phi/r^2) Zt, H_tt = Phi Ztt / r^2 + Phi' Z / r
    # w = grad dphi0 = (Phi' Z, Phi Zt / r)
    # term = rho [ s.H.s - ((s.w) div - s.grad s.w) ]
    # s.grad s . w = sr (dsr_dr w_r + dsth_dr w_t) + sth ((dsr_dth - sth)/r w_r + (dsth_dth + sr)/r w_t)
    def ang(expr):
        return np.sum(expr * dOm, axis=-1)
    # coefficient of Phi''
    a2 = ang(rho * sr**2 * Z)
    # coefficient of Phi'
    wr_c = Z  # w_r per Phi'
    sgsw_r = sr * dsr_dr * wr_c + sth * (dsr_dth - sth) / r * wr_c
    a1 = ang(rho * (2 * sr * sth * Zt / r + sth**2 * Z / r - (sr * wr_c * div - sgsw_r)))
    # coefficient of Phi
    wt_c = Zt / r
    sgsw_t = sr * dsth_dr * wt_c + sth * (dsth_dth + sr) / r * wt_c
    a0 = ang(rho * (-2 * sr * sth * Zt / r**2 + sth**2 * Ztt / r**2 - (sth * wt_c * div - sgsw_t)))
    # Phi'' = 4 pi G rho f + ... via radial Poisson: Phi'' = 4piG rho f - 2 Phi'/r + s(s+1) Phi / r^2
    # (note Z normalization: delta rho = rho f Z, so Poisson for coefficient)
    rr = mod.rq.ravel(); ww = mod.wq.ravel(); rh = mod.rho.ravel()
    a0f = (a0 + a2 * s * (s + 1) / mod.rq**2).ravel()
    a1f = (a1 - 2 * a2 / mod.rq).ravel()
    a2f = a2.ravel()
    # local part from Phi'' source
    K_nl_loc = (a2f * 4 * np.pi * GN * rh)
    # Green's function: Phi(r) = -(4piG/(2s+1)) [ r^{-s-1} int_0^r q r'^{s+2} + r^s int_r^a q r'^{1-s} ], q = rho f
    # Phi'(r) = -(4piG/(2s+1)) [ -(s+1) r^{-s-2} int_0^r ... + s r^{s-1} int_r^a ... ]
    # contribution: sum_i w_i r_i^2 [a0f_i Phi_i + a1f_i Phi'_i]; swap order -> kernel at r'
    cst = -4 * np.pi * GN / (2 * s + 1)
    order = np.argsort(rr)
    rs_, ws_, a0s, a1s = rr[order], ww[order], a0f[order], a1f[order]
    c_in = ws_ * rs_**2 * (a0s * rs_**(-s - 1) + a1s * (-(s + 1)) * rs_**(-s - 2))  # pairs with int_0^r
    c_out = ws_ * rs_**2 * (a0s * rs_**s + a1s * s * rs_**(s - 1) if s > 0 else a0s * 1.0)  # with int_r^a
    if s == 0:
        c_out = ws_ * rs_**2 * a0s
    # for source point r' : contributes q(r') r'^{s+2} * sum_{r_i > r'} c_in_i + q(r') r'^{1-s} * sum_{r_i < r'} c_out_i
    suf = np.cumsum(c_in[::-1])[::-1]; suf = np.concatenate([suf[1:], [0.0]]) + 0.5 * c_in
    pre = np.cumsum(c_out); pre = np.concatenate([[0.0], pre[:-1]]) + 0.5 * c_out
    Kp = cst * (rs_**(s + 2) * suf + rs_**(1 - s) * pre) * rh[order]
    K_nl = np.zeros_like(rr); K_nl[order] = Kp
    # Kp is per unit f at r' with weight w' r'^?; convert to density per unit radius: divide by r'^2 later
    K_nl = K_nl / rr**2 + K_nl_loc
    K_rho = K_loc + K_nl.reshape(mod.rq.shape) * mod.rq**2 * fac
    # velocity kernels (isotropic perturbation, fixed density)
    vsint = (-(8.0 / 3.0) * mu) * div**2 + 2 * (2 * mu) * dd
    vpint = (2 * (kap + 4.0 / 3.0 * mu)) * div**2
    K_vs = np.sum(vsint * Z * dOm, axis=-1) * wr * fac
    K_vp = np.sum(vpint * Z * dOm, axis=-1) * wr * fac
    # per km
    per_km = 1.0 / 6371.0
    return {'rho': K_rho * per_km, 'vs': K_vs * per_km, 'vp': K_vp * per_km, 'gaunt': gaunt}
