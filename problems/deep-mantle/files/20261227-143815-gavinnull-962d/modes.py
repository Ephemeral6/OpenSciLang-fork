"""Independent radial FE spheroidal-mode solver (isotropic PREM, from memory),
full self-gravitation (U,V,P) or Cowling (P dropped).
Units: r in km, rho in g/cm^3, v in km/s, moduli in GPa, omega in rad/s, G' = G_SI*1e3.
Degree-0 density kernel (VS, VP fixed): d f / d ln rho integrated over a shell, in uHz per 100 %.
Two estimates: (a) central finite difference of eigenfrequency, (b) Hellmann-Feynman
(x^T dK x - w^2 x^T dM x)/(2 w x^T M x) with dK, dM from central matrix differences.
"""
import sys, json, math
import numpy as np
from scipy.linalg import eigh, cho_factor, cho_solve

A = 6371.0
G = 6.6723e-11 * 1e3
QK_DEFAULT = 57823.0

# (r_bottom, r_top, rho coeffs, vp coeffs, vs coeffs, Qmu, Qkappa); polynomials in x = r/A
LAYERS = [
    (0.0, 1221.5, [13.0885, 0, -8.8381], [11.2622, 0, -6.3640], [3.6678, 0, -4.4475], 84.6, 1327.7),
    (1221.5, 3480.0, [12.5815, -1.2638, -3.6426, -5.5281], [11.0487, -4.0362, 4.8023, -13.5732], [0], 0, QK_DEFAULT),
    (3480.0, 3630.0, [7.9565, -6.4761, 5.5283, -3.0807], [15.3891, -5.3181, 5.5242, -2.5514], [6.9254, 1.4672, -2.0834, 0.9783], 312, QK_DEFAULT),
    (3630.0, 5600.0, [7.9565, -6.4761, 5.5283, -3.0807], [24.9520, -40.4673, 51.4832, -26.6419], [11.1671, -13.7818, 17.4575, -9.2777], 312, QK_DEFAULT),
    (5600.0, 5701.0, [7.9565, -6.4761, 5.5283, -3.0807], [29.2766, -23.6027, 5.5242, -2.5514], [22.3459, -17.2473, -2.0834, 0.9783], 312, QK_DEFAULT),
    (5701.0, 5771.0, [5.3197, -1.4836], [19.0957, -9.8672], [9.9839, -4.9324], 143, QK_DEFAULT),
    (5771.0, 5971.0, [11.2494, -8.0298], [39.7027, -32.6166], [22.3512, -18.5856], 143, QK_DEFAULT),
    (5971.0, 6151.0, [7.1089, -3.8045], [20.3926, -12.2569], [8.9496, -4.4597], 143, QK_DEFAULT),
    (6151.0, 6291.0, [2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481], 80, QK_DEFAULT),
    (6291.0, 6346.6, [2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481], 600, QK_DEFAULT),
    (6346.6, 6356.0, [2.900], [6.800], [3.900], 600, QK_DEFAULT),
    (6356.0, 6368.0, [2.600], [5.800], [3.200], 600, QK_DEFAULT),
    (6368.0, 6371.0, [1.020], [1.450], [0], 0, QK_DEFAULT),
]

def poly(c, x):
    return sum(ci * x**i for i, ci in enumerate(c))

def layer_props(L, r, omega, pert):
    """rho, kappa, mu at radii r (array within layer L). pert: list of (r1, r2, eps)."""
    r0, r1, cr, cp, cs, qm, qk = L
    x = r / A
    rho = poly(cr, x) * np.ones_like(r)
    vp = poly(cp, x) * np.ones_like(r)
    vs = poly(cs, x) * np.ones_like(r)
    mu = rho * vs**2
    kap = rho * (vp**2 - 4.0 / 3.0 * vs**2)
    if omega is not None:
        lnw = math.log(omega / (2 * math.pi * 1.0))
        if qm > 0:
            mu = mu * (1 + 2.0 / (math.pi * qm) * lnw)
        kap = kap * (1 + 2.0 / (math.pi * qk) * lnw)
    fac = np.ones_like(r)
    for (a1, a2, eps) in pert:
        m = (r > a1) & (r < a2)
        fac = np.where(m, fac * (1 + eps), fac)
    return rho * fac, kap * fac, mu * fac

def gl(n):
    return np.polynomial.legendre.leggauss(n)

def mass_table(pert, extra_breaks):
    """Function returning enclosed mass integral m(r)=int 4 pi rho r^2 dr (g/cc km^3)."""
    breaks = sorted(set([L[0] for L in LAYERS] + [LAYERS[-1][1]] + list(extra_breaks)))
    xg, wg = gl(20)
    cum = [0.0]
    for a, b in zip(breaks[:-1], breaks[1:]):
        rr = 0.5 * (b - a) * xg + 0.5 * (a + b)
        L = which_layer(0.5 * (a + b))
        rho, _, _ = layer_props(L, rr, None, pert)
        cum.append(cum[-1] + 0.5 * (b - a) * np.sum(wg * 4 * np.pi * rho * rr**2))
    breaks = np.array(breaks); cum = np.array(cum)
    def m_of(r, L):
        r = np.atleast_1d(r)
        out = np.empty_like(r)
        for i, ri in enumerate(r):
            j = np.searchsorted(breaks, ri, side='right') - 1
            j = min(max(j, 0), len(breaks) - 2)
            a = breaks[j]
            rr = 0.5 * (ri - a) * xg + 0.5 * (ri + a)
            rho, _, _ = layer_props(which_layer(0.5 * (a + breaks[j + 1])), rr, None, pert)
            out[i] = cum[j] + 0.5 * (ri - a) * np.sum(wg * 4 * np.pi * rho * rr**2)
        return out
    return m_of

def which_layer(r):
    for L in LAYERS:
        if L[0] <= r <= L[1]:
            return L
    raise ValueError(r)

def gll(N):
    # GLL nodes on [-1,1]
    from numpy.polynomial import legendre as Lg
    c = np.zeros(N + 1); c[-1] = 1
    inner = np.real(Lg.legroots(Lg.legder(c)))
    return np.concatenate([[-1.0], np.sort(inner), [1.0]])

def lagrange_basis(nodes, x):
    n = len(nodes)
    phi = np.ones((n, len(x))); dphi = np.zeros((n, len(x)))
    for i in range(n):
        for j in range(n):
            if j != i:
                phi[i] *= (x - nodes[j]) / (nodes[i] - nodes[j])
        # derivative
        for m in range(n):
            if m == i:
                continue
            term = np.ones(len(x)) / (nodes[i] - nodes[m])
            for j in range(n):
                if j != i and j != m:
                    term *= (x - nodes[j]) / (nodes[i] - nodes[j])
            dphi[i] += term
    return phi, dphi

class Mesh:
    def __init__(self, hfine=10.0, hcoarse=40.0, N=5, nq=8, fine=(3380.0, 3871.0), extra=()):
        brk = sorted(set([L[0] for L in LAYERS] + [A, fine[0], fine[1], 3580.0, 3530.0, 3430.0] + list(extra)))
        edges = []
        for a, b in zip(brk[:-1], brk[1:]):
            mid = 0.5 * (a + b)
            h = hfine if fine[0] <= mid <= fine[1] else hcoarse
            ne = max(1, int(math.ceil((b - a) / h - 1e-9)))
            edges.extend(list(np.linspace(a, b, ne + 1)[:-1]))
        edges.append(A)
        self.edges = np.array(edges)
        self.N = N
        self.xn = gll(N)
        self.xq, self.wq = gl(nq)
        self.phi, self.dphi = lagrange_basis(self.xn, self.xq)
        fluid = lambda r: (1221.5 < r < 3480.0) or (6368.0 < r < 6371.0)
        ne = len(self.edges) - 1
        self.ne = ne
        self.efluid = [fluid(0.5 * (self.edges[e] + self.edges[e + 1])) for e in range(ne)]
        # dof numbering: U and P continuous; V continuous except across fluid/solid boundaries
        nnode = ne * N + 1
        self.Uidx = np.arange(nnode)
        self.Pidx = np.arange(nnode) + nnode
        vmap = np.zeros((ne, N + 1), dtype=int)
        cnt = 2 * nnode
        for e in range(ne):
            for i in range(N + 1):
                if i == 0 and e > 0 and self.efluid[e] == self.efluid[e - 1]:
                    vmap[e, 0] = vmap[e - 1, N]
                else:
                    vmap[e, i] = cnt; cnt += 1
        self.vmap = vmap
        self.ndof = cnt

def assemble(mesh, l, omega, pert=(), cowling=False):
    k = math.sqrt(l * (l + 1))
    pbreaks = [p[0] for p in pert] + [p[1] for p in pert]
    m_of = mass_table(pert, pbreaks)
    nd = mesh.ndof
    K = np.zeros((nd, nd)); M = np.zeros((nd, nd))
    N = mesh.N
    for e in range(mesh.ne):
        a, b = mesh.edges[e], mesh.edges[e + 1]
        J = 0.5 * (b - a)
        r = a + (mesh.xq + 1) * J
        L = which_layer(0.5 * (a + b))
        rho, kap, mu = layer_props(L, r, omega, pert)
        g = G * m_of(r, L) / r**2
        U = list(e * N + np.arange(N + 1)); V = list(mesh.vmap[e]); P = list(mesh.Pidx[e * N + np.arange(N + 1)])
        idx = np.array(U + V + P)
        nl = 3 * (N + 1)
        Ke = np.zeros((nl, nl)); Me = np.zeros((nl, nl))
        for q in range(len(r)):
            ri = r[q]; w = mesh.wq[q] * J * ri**2
            Bm = np.zeros((6, nl))
            Bm[0, 0:N + 1] = mesh.phi[:, q]
            Bm[1, 0:N + 1] = mesh.dphi[:, q] / J
            Bm[2, N + 1:2 * N + 2] = mesh.phi[:, q]
            Bm[3, N + 1:2 * N + 2] = mesh.dphi[:, q] / J
            Bm[4, 2 * N + 2:] = mesh.phi[:, q]
            Bm[5, 2 * N + 2:] = mesh.dphi[:, q] / J
            Am = np.zeros((6, 6))
            c1 = np.array([2 / ri, 1, -k / ri, 0, 0, 0])
            c2 = np.array([-2 / ri, 2, k / ri, 0, 0, 0])
            c3 = np.array([k / ri, 0, -1 / ri, 1, 0, 0])
            c4 = np.array([0, 0, 1 / ri, 0, 0, 0])
            Am += kap[q] * np.outer(c1, c1) + mu[q] / 3 * np.outer(c2, c2) + mu[q] * np.outer(c3, c3) \
                + (k * k - 2) * mu[q] * np.outer(c4, c4)
            Am[0, 0] += rho[q] * (4 * np.pi * G * rho[q] - 4 * g[q] / ri)
            Am[0, 2] += rho[q] * k * g[q] / ri; Am[2, 0] += rho[q] * k * g[q] / ri
            if not cowling:
                Am[0, 5] += rho[q]; Am[5, 0] += rho[q]
                Am[2, 4] += rho[q] * k / ri; Am[4, 2] += rho[q] * k / ri
                Am[5, 5] += 1 / (4 * np.pi * G); Am[4, 4] += k * k / (ri**2 * 4 * np.pi * G)
            else:
                Am[5, 5] += 1.0; Am[4, 4] += 1.0  # decoupled dummy
            Mm = np.zeros((6, 6)); Mm[0, 0] = rho[q]; Mm[2, 2] = rho[q]
            Ke += w * Bm.T @ Am @ Bm
            Me += w * Bm.T @ Mm @ Bm
        K[np.ix_(idx, idx)] += Ke
        M[np.ix_(idx, idx)] += Me
    if not cowling:
        K[mesh.Pidx[-1], mesh.Pidx[-1]] += (l + 1) * A / (4 * np.pi * G)
    return K, M

def reduce(mesh, K, M):
    """Remove centre dofs, Schur-eliminate P. Returns Keff, Mss, s-index, and helper to recover P."""
    centre = [0, mesh.vmap[0, 0], mesh.Pidx[0]]
    pset = set(mesh.Pidx[1:].tolist())
    sidx = np.array([i for i in range(mesh.ndof) if i not in centre and i not in pset])
    pidx = mesh.Pidx[1:]
    Kss = K[np.ix_(sidx, sidx)]; Ksp = K[np.ix_(sidx, pidx)]; Kpp = K[np.ix_(pidx, pidx)]
    cf = cho_factor(Kpp)
    X = cho_solve(cf, Ksp.T)
    Keff = Kss - Ksp @ X
    return 0.5 * (Keff + Keff.T), M[np.ix_(sidx, sidx)], sidx, pidx, X

def solve(mesh, l, fmin, fmax, omega_disp, pert=(), cowling=False):
    K, M = assemble(mesh, l, omega_disp, pert, cowling)
    Keff, Mss, sidx, pidx, X = reduce(mesh, K, M)
    w2lo = (2 * np.pi * fmin)**2; w2hi = (2 * np.pi * fmax)**2
    ev, vec = eigh(Keff, Mss, subset_by_value=(w2lo, w2hi))
    full = np.zeros((mesh.ndof, len(ev)))
    full[sidx] = vec
    full[pidx] = -X @ vec
    return np.sqrt(ev) / (2 * np.pi), full, K, M

def energy_frac(mesh, l, x, r1, r2):
    """Kinetic-energy fraction of a mode within r1<r<r2 (element-wise by midpoint)."""
    _, M = None, None
    N = mesh.N; tot = 0; part = 0
    for e in range(mesh.ne):
        a, b = mesh.edges[e], mesh.edges[e + 1]; J = 0.5 * (b - a)
        r = a + (mesh.xq + 1) * J
        rho, _, _ = layer_props(which_layer(0.5 * (a + b)), r, None, ())
        u = mesh.phi.T @ x[e * N + np.arange(N + 1)]; v = mesh.phi.T @ x[mesh.vmap[e]]
        en = np.sum(mesh.wq * J * r**2 * rho * (u**2 + v**2))
        tot += en
        if r1 <= 0.5 * (a + b) <= r2:
            part += en
    return part / tot
