"""Independent degree-n Love numbers of a spherically symmetric PREM-like Earth.

Conventions (own derivation, checked against Takeuchi & Saito 1972 matrix):
 y1=U, y2=sigma_rr (Lagrangian, elastic part), y3=V, y4=sigma_rt, y5=P (total
 incremental potential, force -rho grad P), y6=P'+4 pi G rho U.
 Static fluid core: Saito/Longman form, P''+2P'/r-L P/r^2 = 4 pi G rho' P/g,
 boundary: y4=0, y2=rho_f (g U_b + P), P'_fluid = y6 - 4 pi G rho_f U_b.
 Dynamic fluid core (omega>0): 4-variable system, V eliminated.
Nondimensional: length a, density RS, G=1.
"""
import numpy as np
from scipy.integrate import solve_ivp

A = 6371.0e3
RS = 5000.0
G_SI_DEFAULT = 6.67430e-11

# PREM 1 s isotropic, Dziewonski & Anderson 1981 Table I; ocean replaced by upper crust.
# (r_top_km, rho, vp, vs) polynomials in x=r/a, coefficients ascending.
REGIONS = [
    (1221.5, [13.0885, 0, -8.8381], [11.2622, 0, -6.3640], [3.6678, 0, -4.4475]),
    (3480.0, [12.5815, -1.2638, -3.6426, -5.5281], [11.0487, -4.0362, 4.8023, -13.5732], [0.0]),
    (3630.0, [7.9565, -6.4761, 5.5283, -3.0807], [15.3891, -5.3181, 5.5242, -2.5514], [6.9254, 1.4672, -2.0834, 0.9783]),
    (5600.0, [7.9565, -6.4761, 5.5283, -3.0807], [24.9520, -40.4673, 51.4832, -26.6419], [11.1671, -13.7818, 17.4575, -9.2777]),
    (5701.0, [7.9565, -6.4761, 5.5283, -3.0807], [29.2766, -23.6027, 5.5242, -2.5514], [22.3459, -17.2473, -2.0834, 0.9783]),
    (5771.0, [5.3197, -1.4836], [19.0957, -9.8672], [9.9839, -4.9324]),
    (5971.0, [11.2494, -8.0298], [39.7027, -32.6166], [22.3512, -18.5856]),
    (6151.0, [7.1089, -3.8045], [20.3926, -12.2569], [8.9496, -4.4597]),
    (6346.6, [2.6910, 0.6924], [4.1875, 3.9382], [2.1519, 2.3481]),
    (6356.0, [2.900], [6.800], [3.900]),
    (6371.0, [2.600], [5.800], [3.200]),
]
R_ICB, R_CMB = 1221.5, 3480.0


def pv(c, x):
    return sum(ci * x**i for i, ci in enumerate(c))


def pd(c, x):
    return sum(i * ci * x**(i - 1) for i, ci in enumerate(c) if i > 0)


class Model:
    """Perturbed PREM. shells: list of (r0_km, r1_km, factor); density = rho0 * factor there.
    mode: 'fv' fixed velocity (kappa, mu scale with rho), 'fm' fixed moduli."""

    def __init__(self, shells=(), mode='fv', G=G_SI_DEFAULT):
        # shells: list of (r0_km, r1_km, factor) ; factor multiplies density (piecewise const)
        self.shells = list(shells)
        self.mode = mode
        self.G = G
        T2 = 1.0 / (G * RS)  # T^2
        self.T = np.sqrt(T2)
        self.Mu = RS * A**2 / T2  # modulus unit
        edges = {0.0, R_ICB, R_CMB}
        for reg in REGIONS:
            edges.add(reg[0])
        for s in self.shells:
            edges.add(s[0]); edges.add(s[1])
        self.edges = sorted(e for e in edges if 0.0 <= e <= 6371.0)

    def factor(self, rkm):
        f = 1.0
        for r0, r1, fac in self.shells:
            if r0 <= rkm < r1 or (r1 == 6371.0 and rkm == r1):
                f *= fac
        return f

    def region(self, rkm):
        for reg in REGIONS:
            if rkm < reg[0]:
                return reg
        return REGIONS[-1]

    def props(self, rkm, reg, fac):
        """nondim rho, drho/dr, lambda, mu at radius rkm within region reg."""
        x = rkm / 6371.0
        rho0 = pv(reg[1], x) * 1000.0
        drho0 = pd(reg[1], x) * 1000.0  # per unit x = per unit nondim r
        vp = pv(reg[2], x) * 1000.0
        vs = pv(reg[3], x) * 1000.0
        mu0 = rho0 * vs**2
        lam0 = rho0 * vp**2 - 2 * mu0
        if self.mode == 'fv':
            lam, mu = lam0 * fac, mu0 * fac
        else:
            lam, mu = lam0, mu0
        return rho0 * fac / RS, drho0 * fac / RS, lam / self.Mu, mu / self.Mu


def _solid_rhs(r, Y, mod, reg, fac, L, w2, nsol):
    rho, _, lam, mu = mod.props(r * 6371.0, reg, fac)
    m = Y[-1]
    g = m / r**2
    beta = lam + 2 * mu
    out = np.empty_like(Y)
    for k in range(nsol):
        U, y2, V, y4, P, y6 = Y[6 * k:6 * k + 6]
        dU = (y2 - lam * (2 * U - L * V) / r) / beta
        chi = dU + (2 * U - L * V) / r
        dV = y4 / mu + (V - U) / r
        dy2 = (-w2 * rho * U - (2 * y2 - 2 * lam * chi - 2 * mu * (2 * U - L * V) / r) / r
               + L * y4 / r - 4 * rho * g * U / r + rho * g * L * V / r + rho * y6)
        dy4 = (-w2 * rho * V - 3 * y4 / r - (lam * chi + 2 * mu * U / r) / r
               - 2 * mu * V * (1 - L) / r**2 + rho * g * U / r + rho * P / r)
        dP = y6 - 4 * np.pi * rho * U
        dy6 = -2 * y6 / r + L * P / r**2 + 4 * np.pi * rho * L * V / r
        out[6 * k:6 * k + 6] = [dU, dy2, dV, dy4, dP, dy6]
    out[-1] = 4 * np.pi * r**2 * rho
    return out


def _fluid_dyn_rhs(r, Y, mod, reg, fac, L, w2, nsol):
    rho, _, lam, _ = mod.props(r * 6371.0, reg, fac)
    m = Y[-1]
    g = m / r**2
    out = np.empty_like(Y)
    for k in range(nsol):
        U, y2, P, y6 = Y[4 * k:4 * k + 4]
        V = (rho * (g * U + P) - y2) / (w2 * rho * r)
        dU = y2 / lam - (2 * U - L * V) / r
        dy2 = -w2 * rho * U - 4 * rho * g * U / r + rho * g * L * V / r + rho * y6
        dP = y6 - 4 * np.pi * rho * U
        dy6 = -2 * y6 / r + L * P / r**2 + 4 * np.pi * rho * L * V / r
        out[4 * k:4 * k + 4] = [dU, dy2, dP, dy6]
    out[-1] = 4 * np.pi * r**2 * rho
    return out


def _fluid_sta_rhs(r, Y, mod, reg, fac, L):
    rho, drho, _, _ = mod.props(r * 6371.0, reg, fac)
    P, dP, m = Y
    g = m / r**2
    return [dP, -2 * dP / r + L * P / r**2 + 4 * np.pi * drho * P / g, 4 * np.pi * r**2 * rho]


RT = dict(rtol=1e-11, atol=1e-15, method='DOP853')


def love(mod, n=2, omega_si=0.0, r0_km=0.1, return_state=False):
    L = n * (n + 1)
    w2 = (omega_si * mod.T)**2
    static = omega_si == 0.0
    edges = [e for e in mod.edges if e > r0_km]
    # --- inner core start (leading-order regular solutions)
    r0 = r0_km / 6371.0
    reg = mod.region(r0_km); fac = mod.factor(r0_km)
    rho, _, lam, mu = mod.props(r0_km, reg, fac)
    s1 = [n * r0**(n - 1), 2 * mu * n * (n - 1) * r0**(n - 2), r0**(n - 1), 2 * mu * (n - 1) * r0**(n - 2), 0, 0]
    s1[5] = 4 * np.pi * rho * s1[0]
    chi = (n + 3) * r0**n
    s2 = [r0**(n + 1), lam * chi + 2 * mu * (n + 1) * r0**n, 0, mu * r0**n, 0, 4 * np.pi * rho * r0**(n + 1)]
    s3 = [0, 0, 0, 0, r0**n, n * r0**(n - 1)]
    Y = np.array(s1 + s2 + s3 + [4 / 3 * np.pi * r0**3 * rho])
    rprev = r0
    for e in edges:
        if e > R_ICB:
            break
        reg = mod.region(0.5 * (rprev * 6371 + e)); fac = mod.factor(0.5 * (rprev * 6371 + e))
        sol = solve_ivp(_solid_rhs, (rprev, e / 6371.0), Y, args=(mod, reg, fac, L, w2, 3), **RT)
        Y = sol.y[:, -1]; rprev = e / 6371.0
    m = Y[-1]
    rI = R_ICB / 6371.0
    g = m / rI**2
    regf = mod.region(R_ICB + 1e-6); facf = mod.factor(R_ICB + 1e-6)
    rhof = mod.props(R_ICB + 1e-6, regf, facf)[0]
    Ym = Y[:-1].reshape(3, 6).T  # 6x3
    if static:
        Cm = np.vstack([Ym[3], Ym[1] - rhof * (g * Ym[0] + Ym[4])])
        c = np.linalg.svd(Cm)[2][-1]
        yb = Ym @ c
        Yc = np.array([yb[4], yb[5] - 4 * np.pi * rhof * yb[0], m])
    else:
        c = np.linalg.svd(Ym[3:4])[2][1:].T  # 3x2 null space of y4
        yb = Ym @ c  # 6x2
        Yc = np.concatenate([yb[[0, 1, 4, 5], 0], yb[[0, 1, 4, 5], 1], [m]])
    # --- outer core
    for e in edges:
        if e <= R_ICB or e > R_CMB:
            continue
        mid = 0.5 * (rprev * 6371 + e)
        reg = mod.region(mid); fac = mod.factor(mid)
        if static:
            sol = solve_ivp(_fluid_sta_rhs, (rprev, e / 6371.0), Yc, args=(mod, reg, fac, L), **RT)
        else:
            sol = solve_ivp(_fluid_dyn_rhs, (rprev, e / 6371.0), Yc, args=(mod, reg, fac, L, w2, 2), **RT)
        Yc = sol.y[:, -1]; rprev = e / 6371.0
        if static and e < R_CMB:
            # density jump inside fluid (perturbation edge): P' += 4 pi drho P / g
            r = rprev; gg = Yc[-1] / r**2
            rb = mod.props(e - 1e-6, mod.region(e - 1e-6), mod.factor(e - 1e-6))[0]
            ra = mod.props(e + 1e-6, mod.region(e + 1e-6), mod.factor(e + 1e-6))[0]
            Yc[1] += 4 * np.pi * (ra - rb) * Yc[0] / gg
    m = Yc[-1]
    rC = R_CMB / 6371.0
    g = m / rC**2
    rhoc = mod.props(R_CMB - 1e-6, mod.region(R_CMB - 1e-6), mod.factor(R_CMB - 1e-6))[0]
    if static:
        P, dP = Yc[0], Yc[1]
        v1 = [0, rhoc * P, 0, 0, P, dP]
        v2 = [1, rhoc * g, 0, 0, 0, 4 * np.pi * rhoc]
    else:
        a1 = Yc[0:4]; a2 = Yc[4:8]
        v1 = [a1[0], a1[1], 0, 0, a1[2], a1[3]]
        v2 = [a2[0], a2[1], 0, 0, a2[2], a2[3]]
    v3 = [0, 0, 1, 0, 0, 0]
    Y = np.array(v1 + v2 + v3 + [m])
    for e in edges:
        if e <= R_CMB:
            continue
        mid = 0.5 * (rprev * 6371 + e)
        reg = mod.region(mid); fac = mod.factor(mid)
        sol = solve_ivp(_solid_rhs, (rprev, e / 6371.0), Y, args=(mod, reg, fac, L, w2, 3), **RT)
        Y = sol.y[:, -1]; rprev = e / 6371.0
    m = Y[-1]
    Ym = Y[:-1].reshape(3, 6).T
    gs = m  # r=1
    Mx = np.vstack([Ym[1], Ym[3], Ym[5] + (n + 1) * Ym[4]])
    rhs = np.array([0, 0, 2 * n + 1.0])
    cc = np.linalg.solve(Mx, rhs)
    ys = Ym @ cc
    h = -gs * ys[0]; l = -gs * ys[2]; k = ys[4] - 1
    # unit tidal potential W=+1 (force -grad W); U=-h W/g, V=-l W/g, P(a)=(1+k) W
    out = dict(h=h, k=k, l=l, mass=m * RS * A**3, gsurf=gs * A / mod.T**2)
    return out


if __name__ == '__main__':
    om = 2 * np.pi * 1.93227362 / 86400.0
    for G in (6.6723e-11, 6.67430e-11):
        for r0 in (0.1, 0.05):
            md = Model(G=G)
            print('static G=%g r0=%g' % (G, r0), love(md, r0_km=r0))
        print('M2     G=%g' % G, love(Model(G=G), omega_si=om))
