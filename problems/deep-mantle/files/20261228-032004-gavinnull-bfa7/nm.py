"""Independent check: spheroidal modes of PREM (TI, 3 km ocean, 1 s log dispersion,
full self-gravity) by a spectral-element Rayleigh-Ritz method in (U, V, P), and the
degree-s fixed-velocity density response of m=0 singlets obtained by varying rho and
phi0 in the hydrostatic volume-form energy, with (r, theta) quadrature.
Nondimensional: r/6371 km, rho/5515 kg m^-3, time unit (pi G 5515)^-1/2 => 4 pi G = 4.
Convention: s = U Y rhat + V dY/dtheta thetahat (V has no 1/k factor), k^2 = l(l+1).
"""
import numpy as np, sys, json, os
from numpy.polynomial import legendre as Lg
import scipy.sparse as sp
import scipy.sparse.linalg as sla

RE = 6371.0; RHOB = 5515.0; G = 6.6723e-11
TU = 1.0 / np.sqrt(np.pi * G * RHOB)          # time unit, s
VU = RE * 1e3 / TU / 1e3                       # velocity unit, km/s
TI = int(os.environ.get('TI', '1'))
RC = 3480.0

# ---------------- PREM (Dziewonski & Anderson 1981), x = r/6371 ----------------
BOUNDS = [0.0, 1221.5, 3480.0, 3630.0, 5600.0, 5701.0, 5771.0, 5971.0, 6151.0,
          6291.0, 6346.6, 6356.0, 6368.0, 6371.0]
FLUID = {1, 12}
def prem(r, reg):
    x = r / RE
    p = lambda *c: sum(ci * x**i for i, ci in enumerate(c))
    eta = 1.0
    if reg == 0:
        rho = p(13.0885, 0, -8.8381); vp = p(11.2622, 0, -6.3640); vs = p(3.6678, 0, -4.4475); qm, qk = 84.6, 1327.7
    elif reg == 1:
        rho = p(12.5815, -1.2638, -3.6426, -5.5281); vp = p(11.0487, -4.0362, 4.8023, -13.5732); vs = 0 * x; qm, qk = np.inf, 57823.
    elif reg in (2, 3, 4):
        rho = p(7.9565, -6.4761, 5.5283, -3.0807)
        if reg == 2: vp = p(15.3891, -5.3181, 5.5242, -2.5514); vs = p(6.9254, 1.4672, -2.0834, 0.9783)
        if reg == 3: vp = p(24.9520, -40.4673, 51.4832, -26.6419); vs = p(11.1671, -13.7818, 17.4575, -9.2777)
        if reg == 4: vp = p(29.2766, -23.6027, 5.5242, -2.5514); vs = p(22.3459, -17.2473, -2.0834, 0.9783)
        qm, qk = 312., 57823.
    elif reg == 5:
        rho = p(5.3197, -1.4836); vp = p(19.0957, -9.8672); vs = p(9.9839, -4.9324); qm, qk = 143., 57823.
    elif reg == 6:
        rho = p(11.2494, -8.0298); vp = p(39.7027, -32.6166); vs = p(22.3512, -18.5856); qm, qk = 143., 57823.
    elif reg == 7:
        rho = p(7.1089, -3.8045); vp = p(20.3926, -12.2569); vs = p(8.9496, -4.4597); qm, qk = 143., 57823.
    elif reg in (8, 9):
        rho = p(2.6910, 0.6924); qm, qk = (80. if reg == 8 else 600.), 57823.
        if TI:
            vpv = p(0.8317, 7.2180); vph = p(3.5908, 4.6172); vsv = p(5.8582, -1.4678); vsh = p(-1.0839, 5.7176); eta = p(3.3687, -2.4778)
            return rho, vpv, vph, vsv, vsh, eta, qm, qk
        vp = p(4.1875, 3.9382); vs = p(2.1519, 2.3481)
    elif reg == 10:
        rho = 2.9 + 0 * x; vp = 6.8 + 0 * x; vs = 3.9 + 0 * x; qm, qk = 600., 57823.
    elif reg == 11:
        rho = 2.6 + 0 * x; vp = 5.8 + 0 * x; vs = 3.2 + 0 * x; qm, qk = 600., 57823.
    elif reg == 12:
        rho = 1.02 + 0 * x; vp = 1.45 + 0 * x; vs = 0 * x; qm, qk = np.inf, 57823.
    return rho, vp, vp, vs, vs, eta + 0 * x, qm, qk

def material(r, reg, om, scale=None):
    """Love moduli A,C,F,L,N (nondim) and rho at angular freq om (nondim).
    Linear-in-ln(omega) modulus dispersion referred to 1 s; returns also d/dln(omega)."""
    rho, vpv, vph, vsv, vsh, eta, qm, qk = prem(r, reg)
    rho = rho * 1e3 / RHOB
    vpv, vph, vsv, vsh = [v / VU for v in (vpv, vph, vsv, vsh)]
    A = rho * vph**2; C = rho * vpv**2; L = rho * vsv**2; N = rho * vsh**2; F = eta * (A - 2 * L)
    if scale is not None:
        f = scale(r, reg); rho = rho * f; A, C, F, L, N = [m * f for m in (A, C, F, L, N)]
    lnr = np.log(om / (2 * np.pi * TU))      # omega / omega0, omega0 = 2 pi rad/s
    dm = 2.0 / (np.pi * qm); dk = 2.0 / (np.pi * qk)
    # split each modulus into bulk-like and shear-like parts (isotropic: kappa, mu)
    def disp(c):
        return 1 + c * lnr
    Ab, Cb, Fb = A - 4 / 3 * N, C - 4 / 3 * L, F + 2 / 3 * L
    out = {}
    out['rho'] = rho
    out['A'] = Ab * disp(dk) + 4 / 3 * N * disp(dm)
    out['C'] = Cb * disp(dk) + 4 / 3 * L * disp(dm)
    out['F'] = Fb * disp(dk) - 2 / 3 * L * disp(dm)
    out['L'] = L * disp(dm); out['N'] = N * disp(dm)
    out['dA'] = Ab * dk + 4 / 3 * N * dm; out['dC'] = Cb * dk + 4 / 3 * L * dm
    out['dF'] = Fb * dk - 2 / 3 * L * dm; out['dL'] = L * dm; out['dN'] = N * dm
    return out

# ---------------- mesh ----------------
def make_mesh(hfine=8.0, hmid=25.0, hcore=60.0, extra=(100., 191., 200., 391.)):
    cuts = sorted(set(BOUNDS + [RC + h for h in extra]))
    els = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        reg = max(i for i in range(len(BOUNDS) - 1) if BOUNDS[i] <= a + 1e-9)
        # local target size
        def hs(r):
            if 3000 <= r <= 4150: return hfine
            if r < 2500: return hcore
            return hmid
        n = max(1, int(np.ceil((b - a) / hs(0.5 * (a + b)))))
        e = np.linspace(a, b, n + 1)
        for i in range(n): els.append((e[i], e[i + 1], reg))
    return els

def gll(p):
    x = np.concatenate([[-1.0], np.sort(np.real(Lg.legroots(Lg.legder([0] * p + [1])))), [1.0]])
    return x

class Basis:
    def __init__(self, p):
        self.p = p; self.xn = gll(p)
        V = np.vander(self.xn, p + 1, increasing=True)
        self.Ci = np.linalg.inv(V)          # coefficient matrix: phi_i(x) = sum_k Ci[k,i] x^k
    def ev(self, x):
        Vx = np.vander(x, self.p + 1, increasing=True)
        dV = np.zeros_like(Vx); dV[:, 1:] = Vx[:, :-1] * np.arange(1, self.p + 1)
        return Vx @ self.Ci, dV @ self.Ci

class Model:
    def __init__(self, p=6, scale=None, **mk):
        self.p = p; self.B = Basis(p); self.scale = scale
        self.els = make_mesh(**mk)
        ne = len(self.els)
        # numbering: U, P continuous; V duplicated at fluid-solid boundaries
        self.nnode = ne * p + 1
        vmap = np.zeros((ne, p + 1), int); c = 0
        for e, (a, b, reg) in enumerate(self.els):
            if e == 0: vmap[e, 0] = c; c += 1
            else:
                prev = self.els[e - 1][2]
                if (prev in FLUID) != (reg in FLUID): vmap[e, 0] = c; c += 1
                else: vmap[e, 0] = vmap[e - 1, p]
            for i in range(1, p + 1): vmap[e, i] = c; c += 1
        self.vmap = vmap; self.nV = c
        self.umap = np.array([[e * p + i for i in range(p + 1)] for e in range(ne)])
        self.nU = self.nnode; self.nP = self.nnode
        self.N = self.nU + self.nV + self.nP
        self.xq, self.wq = Lg.leggauss(p + 4)
        self.phi, self.dphi = self.B.ev(self.xq)
        self._mass_nodes()

    def rho_at(self, r, reg):
        rho = prem(r, reg)[0] * 1e3 / RHOB
        if self.scale is not None: rho = rho * self.scale(r, reg)
        return rho

    def _mass_nodes(self):
        # cumulative int_0^r rho r^2 dr at element ends (nondim r)
        xg, wg = Lg.leggauss(10)
        m = [0.0]
        for (a, b, reg) in self.els:
            rr = 0.5 * (a + b) + 0.5 * (b - a) * xg
            m.append(m[-1] + np.sum(wg * self.rho_at(rr, reg) * (rr / RE)**2) * 0.5 * (b - a) / RE)
        self.mcum = np.array(m)

    def grav(self, e, r):
        a, b, reg = self.els[e]
        xg, wg = Lg.leggauss(10)
        r = np.atleast_1d(r)
        out = np.empty_like(r)
        for i, ri in enumerate(r):
            rr = 0.5 * (a + ri) + 0.5 * (ri - a) * xg
            out[i] = self.mcum[e] + np.sum(wg * self.rho_at(rr, reg) * (rr / RE)**2) * 0.5 * (ri - a) / RE
        x = r / RE
        return 4.0 * out / x**2

    def dofs(self, e):
        return np.concatenate([self.umap[e], self.nU + self.vmap[e], self.nU + self.nV + self.umap[e]])

    def assemble(self, l, om):
        k2 = l * (l + 1.0)
        p = self.p; n = p + 1
        rows, cols, kv, dkv, mv = [], [], [], [], []
        for e, (a, b, reg) in enumerate(self.els):
            h = (b - a) / RE; r = (0.5 * (a + b) + 0.5 * (b - a) * self.xq) / RE
            w = self.wq * 0.5 * h * r**2
            mat = material(r * RE, reg, om, self.scale)
            rho = mat['rho']; g = self.grav(e, r * RE)
            ph = self.phi; dph = self.dphi * 2.0 / h
            Z = np.zeros_like(ph)
            # field operators F_a = Bq[a] @ local dofs ; local dofs = [U(n), V(n), P(n)]
            Bq = np.zeros((len(r), 6, 3 * n))
            Bq[:, 0, 0:n] = ph; Bq[:, 1, 0:n] = dph
            Bq[:, 2, n:2*n] = ph; Bq[:, 3, n:2*n] = dph
            Bq[:, 4, 2*n:] = ph; Bq[:, 5, 2*n:] = dph
            def elastic(A, C, F, L, N):
                Cm = np.zeros((len(r), 6, 6))
                Cm[:, 1, 1] += C
                Cm[:, 0, 1] += 2 * F / r; Cm[:, 1, 0] += 2 * F / r
                Cm[:, 1, 2] += -F * k2 / r; Cm[:, 2, 1] += -F * k2 / r
                Cm[:, 0, 0] += (A - N) * 4 / r**2; Cm[:, 2, 2] += (A - N) * k2**2 / r**2
                Cm[:, 0, 2] += -(A - N) * 2 * k2 / r**2; Cm[:, 2, 0] += -(A - N) * 2 * k2 / r**2
                Cm[:, 2, 2] += N * k2 * (k2 - 2) / r**2
                ev = np.zeros((len(r), 6)); ev[:, 0] = 1 / r; ev[:, 2] = -1 / r; ev[:, 3] = 1.0
                Cm += (L * k2)[:, None, None] * ev[:, :, None] * ev[:, None, :]
                return Cm
            Cm = elastic(mat['A'], mat['C'], mat['F'], mat['L'], mat['N'])
            dCm = elastic(mat['dA'], mat['dC'], mat['dF'], mat['dL'], mat['dN'])
            Cm[:, 0, 0] += 4 * rho**2 - 4 * rho * g / r
            Cm[:, 0, 2] += rho * g * k2 / r; Cm[:, 2, 0] += rho * g * k2 / r
            Cm[:, 0, 5] += rho; Cm[:, 5, 0] += rho
            Cm[:, 2, 4] += rho * k2 / r; Cm[:, 4, 2] += rho * k2 / r
            Cm[:, 5, 5] += 0.25; Cm[:, 4, 4] += 0.25 * k2 / r**2
            Mm = np.zeros((len(r), 6, 6)); Mm[:, 0, 0] = rho; Mm[:, 2, 2] = rho * k2
            Ke = np.einsum('q,qai,qab,qbj->ij', w, Bq, Cm, Bq)
            dKe = np.einsum('q,qai,qab,qbj->ij', w, Bq, dCm, Bq)
            Me = np.einsum('q,qai,qab,qbj->ij', w, Bq, Mm, Bq)
            d = self.dofs(e)
            rows.append(np.repeat(d, 3 * n)); cols.append(np.tile(d, 3 * n))
            kv.append(Ke.ravel()); dkv.append(dKe.ravel()); mv.append(Me.ravel())
        rows = np.concatenate(rows); cols = np.concatenate(cols)
        K = sp.coo_matrix((np.concatenate(kv), (rows, cols)), shape=(self.N, self.N)).tocsr()
        dK = sp.coo_matrix((np.concatenate(dkv), (rows, cols)), shape=(self.N, self.N)).tocsr()
        M = sp.coo_matrix((np.concatenate(mv), (rows, cols)), shape=(self.N, self.N)).tocsr()
        # exterior potential energy (1/4piG)(l+1) a P(a)^2
        ps = self.nU + self.nV + self.umap[-1, -1]
        K = K + sp.coo_matrix(([0.25 * (l + 1)], ([ps], [ps])), shape=K.shape).tocsr()
        # Dirichlet at r=0
        drop = {self.umap[0, 0], self.nU + self.vmap[0, 0], self.nU + self.nV + self.umap[0, 0]}
        keep = np.array([i for i in range(self.N) if i not in drop])
        return K, dK, M, keep

    def solve(self, l, nu_guess_uHz, nev=4, tol=1e-9, maxit=12):
        """nearest eigenvalue to guess, iterating the dispersion to self-consistency."""
        om = 2 * np.pi * nu_guess_uHz * 1e-6 * TU
        for it in range(maxit):
            K, dK, M, keep = self.assemble(l, om)
            Kk = K[keep][:, keep]; Mk = M[keep][:, keep]
            ptr = np.array([i >= self.nU + self.nV for i in keep])
            sig = om**2
            lu = sla.splu((Kk - sig * Mk).tocsc())
            iu = np.where(~ptr)[0]; npt = len(keep)
            Muu = Mk[iu][:, iu]
            def opinv(b):
                full = np.zeros(npt); full[iu] = b
                return lu.solve(full)[iu]
            # shift-invert: (Kc - sig M)^-1 M x = theta x, Kc = P-condensed stiffness
            A = sla.LinearOperator((len(iu), len(iu)), matvec=lambda b: opinv(Muu @ b))
            th, X = sla.eigs(A, k=nev, which='LM', tol=1e-13)
            th = np.real(th); X = np.real(X)
            lam = sig + 1.0 / th
            order = np.argsort(np.abs(lam - sig)); lam = lam[order]; X = X[:, order]
            x = X[:, 0]
            # recover full vector incl. P (solution of the full system is theta*[x; p])
            full = np.zeros(npt); full[iu] = Muu @ x
            y = lu.solve(full)
            y = y / np.max(np.abs(y[iu]))
            lam0 = (y @ (Kk @ y)) / (y @ (Mk @ y))
            om_new = np.sqrt(lam0)
            conv = abs(om_new - om) / om < tol
            om = om_new
            if conv and it > 0: break
        xfull = np.zeros(self.N); xfull[keep] = y
        nus = np.sqrt(np.abs(lam)) / (2 * np.pi * TU) * 1e6
        self.last = dict(K=K, dK=dK, M=M)
        return om, xfull, nus

    def fields(self, x, e, xi):
        """U,U',V,V',P,P' at reference coords xi in element e (derivs wrt nondim r)."""
        a, b, reg = self.els[e]; h = (b - a) / RE
        ph, dph = self.B.ev(xi); dph = dph * 2 / h
        u = x[self.umap[e]]; v = x[self.nU + self.vmap[e]]; pp = x[self.nU + self.nV + self.umap[e]]
        return ph @ u, dph @ u, ph @ v, dph @ v, ph @ pp, dph @ pp
