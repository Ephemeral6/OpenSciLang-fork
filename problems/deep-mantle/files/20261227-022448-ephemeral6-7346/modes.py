# Copy of the radial solver from the same account (record 20261227-015429-ephemeral6-b2ec, PR #418),
# with two added lines that keep and recover the condensed potential P (marked "added for density kernels").
# Spheroidal normal modes of isotropic PREM (with 3 km ocean), full self-gravitation,
# radial finite elements (U, V, P), and first-order s-dependent kernels for VS and VP.
# Written for this verification; formulas follow the energy functional of
# Dahlen & Tromp (1998) ch. 8 for a spherically symmetric, hydrostatic, isotropic Earth:
#   omega^2 * int rho (U^2+V^2) r^2 dr = int [ kappa (U'+F/r)^2 + mu/3 (2U'-F/r)^2
#        + mu (V'-V/r+kU/r)^2 + (k^2-2) mu V^2/r^2
#        + rho (4 pi G rho U^2 - g U (4U - 2kV)/r) + 2 rho (U P' + k V P/r)
#        + (P'^2 + k^2 P^2/r^2)/(4 pi G) ] r^2 dr + (l+1) a P(a)^2/(4 pi G),
#   F = 2U - kV, k^2 = l(l+1);  u = U Y r^ + V k^-1 grad1 Y.
import os
import numpy as np, scipy.linalg as sl
DISP_DEFAULT = os.environ.get('NODISP') is None
USE_TI = os.environ.get('TI') is not None
# PREM transverse isotropy for 6151-6346.6 km (regions 8, 9): vpv, vph, vsv, vsh, eta in x=r/RE
TI = {'vpv': [0.8317, 7.2180], 'vph': [3.5908, 4.6172], 'vsv': [5.8582, -1.4678], 'vsh': [-1.0839, 5.7176], 'eta': [3.3687, -2.4778]}
from numpy.polynomial.legendre import leggauss

G = 6.6723e-11; RE = 6371e3
# (r_top_km, rho, vp, vs (g/cc, km/s polynomials in x=r/RE), Q_mu)
REG = [(1221.5, [13.0885, 0, -8.8381], [11.2622, 0, -6.3640], [3.6678, 0, -4.4475], 84.6),
       (3480.0, [12.5815, -1.2638, -3.6426, -5.5281], [11.0487, -4.0362, 4.8023, -13.5732], [0], 1e30),
       (3630.0, [7.9565, -6.4761, 5.5283, -3.0807], [15.3891, -5.3181, 5.5242, -2.5514], [6.9254, 1.4672, -2.0834, 0.9783], 312),
       (5600.0, [7.9565, -6.4761, 5.5283, -3.0807], [24.9520, -40.4673, 51.4832, -26.6419], [11.1671, -13.7818, 17.4575, -9.2777], 312),
       (5701.0, [7.9565, -6.4761, 5.5283, -3.0807], [29.2766, -23.6027, 5.5242, -2.5514], [22.3459, -17.2473, -2.0834, 0.9783], 312),
       (5771.0, [5.3197, -1.4836], [19.0957, -9.8672], [9.9839, -4.9324], 143),
       (5971.0, [11.2494, -8.0298], [39.7027, -32.6166], [22.3512, -18.5856], 143),
       (6151.0, [7.1089, -3.8045], [20.3926, -12.2569], [8.9496, -4.4597], 143),
       (6291.0, [2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481], 80),
       (6346.6, [2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481], 600),
       (6356.0, [2.900], [6.800], [3.900], 600),
       (6368.0, [2.600], [5.800], [3.200], 600),
       (6371.0, [1.020], [1.450], [0], 1e30)]
RBOT = [0.0] + [R[0] for R in REG[:-1]]

def pv(c, x): return sum(ci * x**i for i, ci in enumerate(c))

def props(r_m, k):
    x = r_m / RE; R = REG[k]
    return pv(R[1], x) * 1e3, pv(R[2], x) * 1e3, pv(R[3], x) * 1e3, R[4]

def mesh(h_cmb=8.0, h_m=25.0, h_core=40.0):
    """elements as (a_km, b_km, region)"""
    els = []
    for k, R in enumerate(REG):
        a, b = RBOT[k], R[0]
        cuts = [a, b]
        if k in (1, 2, 3):
            cuts = sorted(set([a, b] + [c for c in (3180., 3780., 4080.) if a < c < b]))
        for a2, b2 in zip(cuts[:-1], cuts[1:]):
            mid = (a2 + b2) / 2
            h = h_cmb if 3180 <= mid <= 4080 else (h_core if mid < 3180 else h_m)
            n = max(1, int(np.ceil((b2 - a2) / h)))
            e = np.linspace(a2, b2, n + 1)
            els += [(e[i], e[i + 1], k) for i in range(n)]
    return els

def gravity(r_m):
    """g(r) for an array of radii (m), exact polynomial mass integration"""
    xq, wq = leggauss(12)
    out = np.zeros_like(r_m)
    for i, r in enumerate(np.ravel(r_m)):
        M = 0.0
        for k, R in enumerate(REG):
            a, b = RBOT[k] * 1e3, min(R[0] * 1e3, r)
            if b <= a: break
            rr = (a + b) / 2 + (b - a) / 2 * xq
            M += np.sum((b - a) / 2 * wq * 4 * np.pi * rr**2 * pv(R[1], rr / RE) * 1e3)
        out.flat[i] = G * M / r**2 if r > 0 else 0.0
    return out

PDEG = 4
_gll = np.concatenate([[-1], np.sort(np.real(np.polynomial.legendre.Legendre.basis(PDEG).deriv().roots())), [1]])
QX, QW = leggauss(PDEG + 4)

def lagrange(xq):
    n = len(_gll); L = np.ones((len(xq), n)); D = np.zeros((len(xq), n))
    for j in range(n):
        for m in range(n):
            if m != j: L[:, j] *= (xq - _gll[m]) / (_gll[j] - _gll[m])
        for m in range(n):
            if m == j: continue
            t = np.ones(len(xq)) / (_gll[j] - _gll[m])
            for q in range(n):
                if q in (j, m): continue
                t *= (xq - _gll[q]) / (_gll[j] - _gll[q])
            D[:, j] += t
    return L, D
LQ, DQ = lagrange(QX)

class Earth:
    def __init__(s, els, pert=None):
        """pert: function(r_m, region) -> (dlnvs, dlnvp) applied with rho fixed"""
        s.els = els; n = len(QX)
        s.r = np.zeros((len(els), n)); s.w = np.zeros_like(s.r)
        s.rho = np.zeros_like(s.r); s.vp = np.zeros_like(s.r); s.vs = np.zeros_like(s.r); s.Q = np.zeros_like(s.r)
        for e, (a, b, k) in enumerate(els):
            r = ((a + b) / 2 + (b - a) / 2 * QX) * 1e3
            s.r[e] = r; s.w[e] = (b - a) / 2 * QW * 1e3
            rho, vp, vs, Q = props(r, k)
            if pert is not None:
                dvs, dvp = pert(r, k); vs = vs * (1 + dvs); vp = vp * (1 + dvp)
            s.rho[e], s.vp[e], s.vs[e], s.Q[e] = rho, vp, vs, Q
        s.g = gravity(s.r)
        s.ti = np.array([USE_TI and k in (8, 9) for (_, _, k) in els])
        x = s.r / RE
        s.tA = s.rho * (pv(TI['vph'], x) * 1e3)**2; s.tC = s.rho * (pv(TI['vpv'], x) * 1e3)**2
        s.tL = s.rho * (pv(TI['vsv'], x) * 1e3)**2; s.tN = s.rho * (pv(TI['vsh'], x) * 1e3)**2
        s.tF = pv(TI['eta'], x) * (s.tA - 2 * s.tL)
        s.fluid = np.array([REG[k][3] == [0] for (_, _, k) in els])

    def moduli(s, omega, disp=None):
        disp = DISP_DEFAULT if disp is None else disp
        mu0 = s.rho * s.vs**2
        f = (1 + 2 / np.pi * np.log(omega / (2 * np.pi)) / s.Q) if disp else 1.0
        mu = mu0 * f
        kap = s.rho * s.vp**2 - 4 / 3 * mu0
        return kap, mu

    def dofs(s):
        E = len(s.els); n = PDEG + 1
        Ui = np.zeros((E, n), int); Vi = np.zeros((E, n), int); Pi = np.zeros((E, n), int); c = 0
        for arr, slip in ((Ui, False), (Vi, True), (Pi, False)):
            for e in range(E):
                if e > 0 and not (slip and s.fluid[e] != s.fluid[e - 1]):
                    arr[e, 0] = arr[e - 1, -1]
                else:
                    arr[e, 0] = c; c += 1
                for j in range(1, n): arr[e, j] = c; c += 1
        return Ui, Vi, Pi, c

    def assemble(s, l, omega, disp=None):
        k = np.sqrt(l * (l + 1.0)); kap, mu = s.moduli(omega, disp)
        Ui, Vi, Pi, N = s.dofs(); s.idx = (Ui, Vi, Pi, N)
        A = np.zeros((N, N)); B = np.zeros((N, N))
        n = PDEG + 1; Z = np.zeros_like(LQ)
        for e, (a, b, _) in enumerate(s.els):
            J = (b - a) * 1e3 / 2; r = s.r[e]; wr = s.w[e] * r**2; rho = s.rho[e]; g = s.g[e]
            D = DQ / J
            U = np.hstack([LQ, Z, Z]); V = np.hstack([Z, LQ, Z]); Pp = np.hstack([Z, Z, LQ])
            dU = np.hstack([D, Z, Z]); dV = np.hstack([Z, D, Z]); dP = np.hstack([Z, Z, D])
            F = (2 * U - k * V) / r[:, None]
            div = dU + F; f1 = 2 * dU - F; f2 = dV - V / r[:, None] + k * U / r[:, None]
            q = lambda X, c, Y: (X.T * (wr * c)) @ Y
            if s.ti[e]:
                fac = mu[e] / (s.rho[e] * s.vs[e]**2)        # dispersion factor applied to L, N
                dm = (fac - 1) * (s.tL[e] + s.tN[e]) / 2
                Ac, Cc, Fc = s.tA[e] + 4 / 3 * dm, s.tC[e] + 4 / 3 * dm, s.tF[e] - 2 / 3 * dm
                Lc, Nc = s.tL[e] * fac, s.tN[e] * fac
                Ae = q(dU, Cc, dU) + q(dU, Fc, F) + q(F, Fc, dU) + q(F, Ac - Nc, F) + q(f2, Lc, f2) + q(V, (k * k - 2) * Nc / r**2, V)
            else:
                Ae = q(div, kap[e], div) + q(f1, mu[e] / 3, f1) + q(f2, mu[e], f2) + q(V, (k * k - 2) * mu[e] / r**2, V)
            Ae += q(U, 4 * np.pi * G * rho**2, U)
            C = q(U, rho * g / r, 2 * U - k * V); Ae -= (C + C.T)
            C = q(U, rho, dP) + q(V, rho * k / r, Pp); Ae += (C + C.T)
            Ae += q(dP, 1 / (4 * np.pi * G), dP) + q(Pp, k * k / r**2 / (4 * np.pi * G), Pp)
            Be = q(U, rho, U) + q(V, rho, V)
            ix = np.concatenate([Ui[e], Vi[e], Pi[e]])
            A[np.ix_(ix, ix)] += Ae; B[np.ix_(ix, ix)] += Be
        top = Pi[-1, -1]; A[top, top] += (l + 1) * RE / (4 * np.pi * G)
        # Dirichlet at centre (l >= 2): U = V = P = 0
        fixed = {Ui[0, 0], Vi[0, 0], Pi[0, 0]}
        pset = set(Pi.ravel()) - fixed
        uset = (set(Ui.ravel()) | set(Vi.ravel())) - fixed
        iu = np.array(sorted(uset)); ip = np.array(sorted(pset))
        Kuu = A[np.ix_(iu, iu)]; Kup = A[np.ix_(iu, ip)]; Kpp = A[np.ix_(ip, ip)]
        Keff = Kuu - Kup @ np.linalg.solve(Kpp, Kup.T)
        s._Kup, s._Kpp, s._ip = Kup, Kpp, ip   # kept so P can be recovered (added for density kernels)
        return Keff, B[np.ix_(iu, iu)], iu

    def solve(s, l, f_guess, disp=None, iters=3, win=0.02):
        om = 2 * np.pi * f_guess * 1e-6
        for _ in range(iters):
            K, M, iu = s.assemble(l, om, disp)
            lo = (om * (1 - win))**2; hi = (om * (1 + win))**2
            w, v = sl.eigh(K, M, subset_by_value=(lo, hi))
            best = None
            for j in range(len(w)):
                x = np.zeros(s.idx[3]); x[iu] = v[:, j]
                Ue, Ve = s.fields(x)[:2]
                ke = s.rho * (Ue**2 + Ve**2) * s.w * s.r**2
                near = ((s.r > 3180e3) & (s.r < 3780e3))
                frac = ke[near].sum() / ke.sum()
                score = abs(np.sqrt(w[j]) - om) / om - 0.01 * frac
                if best is None or score < best[0]: best = (score, w[j], x, frac)
            om = np.sqrt(best[1])
        s.omega = om; s.x = best[2]; s.frac = best[3]; s.l = l
        s.x[s._ip] = -np.linalg.solve(s._Kpp, s._Kup.T @ s.x[iu])   # static condensation: recover P
        s.allf = np.sqrt(w) / (2 * np.pi) * 1e6
        return om / (2 * np.pi) * 1e6

    def fields(s, x):
        Ui, Vi, Pi, N = s.idx
        J = np.array([(b - a) * 1e3 / 2 for (a, b, _) in s.els])[:, None]
        U = np.einsum('qj,ej->eq', LQ, x[Ui]); V = np.einsum('qj,ej->eq', LQ, x[Vi])
        dU = np.einsum('qj,ej->eq', DQ, x[Ui]) / J; dV = np.einsum('qj,ej->eq', DQ, x[Vi]) / J
        return U, V, dU, dV

def legendre_norm(l, mu):
    """normalized Y_l0(theta) and its theta-derivatives, mu=cos(theta)"""
    c = np.zeros(l + 1); c[l] = 1
    P = np.polynomial.legendre.legval(mu, c)
    dP = np.polynomial.legendre.legval(mu, np.polynomial.legendre.legder(c))
    d2P = np.polynomial.legendre.legval(mu, np.polynomial.legendre.legder(c, 2))
    N = np.sqrt((2 * l + 1) / (4 * np.pi)); st = np.sqrt(1 - mu**2)
    return N * P, N * (-st * dP), N * (st**2 * d2P - mu * dP)

def kernels(E, s_deg, nth=160):
    """K_beta, K_alpha for c_{s0} (micro Hz) per unit dln(v)_{s0} (orthonormal Y, CS phase),
    per metre of radius, at the element quadrature points.  rho fixed."""
    l = E.l; k = np.sqrt(l * (l + 1.0)); om = E.omega
    kap, mu = E.moduli(om)
    U, V, dU, dV = E.fields(E.x)
    T = np.sum(E.rho * (U**2 + V**2) * E.w * E.r**2)
    mu_t, wt = leggauss(nth)
    Y, Yt, Ytt = legendre_norm(l, mu_t)
    Ys = legendre_norm(s_deg, mu_t)[0]
    st = np.sqrt(1 - mu_t**2); cot = mu_t / st
    gam = 2 * np.pi * np.sum(wt * Y * Y * Ys)
    r = E.r[..., None]
    err = dU[..., None] * Y
    ett = (U[..., None] * Y + V[..., None] / k * Ytt) / r
    epp = (U[..., None] * Y + V[..., None] / k * cot * Yt) / r
    ert = 0.5 * (dV[..., None] / k - V[..., None] / (k * r) + U[..., None] / r) * Yt
    tr = err + ett + epp
    dd = err**2 + ett**2 + epp**2 + 2 * ert**2 - tr**2 / 3
    Ak = 2 * np.pi * np.sum(wt * Ys * tr**2, axis=-1)
    Am = 2 * np.pi * np.sum(wt * Ys * dd, axis=-1)
    # delta(omega^2) T = int r^2 dr [dkap Ak + 2 dmu Am];  df = d(omega^2)/(2 omega)/(2 pi)
    conv = 1e6 / (2 * om * 2 * np.pi * T * gam)
    Kb = (-(8 / 3) * E.rho * E.vs**2 * Ak + 4 * mu * Am) * E.r**2 * conv      # dln vs
    Ka = (2 * E.rho * E.vp**2 * Ak) * E.r**2 * conv           # dln vp
    return Kb, Ka, gam
