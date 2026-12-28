"""Independent check of PRD 112, 026031 (Ying 2025), eqs. (2.14), (2.18), (3.16)-(3.17), (3.27)-(3.38).

1. Symbolic (sympy): with the published definitions R = cosh^2(lambda*rho), lambda = n/(2 r0),
   beta = ln a, Phi = 2*phi - beta (eq. 3.10), compute H, Pi_beta, Pi_Phi.
2. Numeric (scipy): integrate eq. (3.27) psi'' + (k^2 + 4 L^2 e^{-2 Phi}) psi = 0 from Phi -> +inf
   with the tunnelling condition psi ~ e^{+ik Phi}, then split psi at large z = 2 L e^{-Phi} into
   e^{+iz}/sqrt(z) and e^{-iz}/sqrt(z) parts and compare |A|^2/|B|^2 with exp(-2 pi k).
3. Unit dependence: P = exp(-2 pi lambda) for one black hole with lambda written in different length units.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

# ---- 1. symbolic -------------------------------------------------------------
rho, lam, n, r0, t = sp.symbols('rho lambda n r_0 t', positive=True)
# large-n metric (2.10) with R = cosh^2(lambda rho): g_rho_rho = r0^2/n^2 * R^(2/n) * R'^2/(R(R-1))
R = sp.cosh(lam * rho) ** 2
g_rr_n = (r0 ** 2 / n ** 2) * R ** (2 / n) * sp.diff(R, rho) ** 2 / (R * (R - 1))
g_rr = sp.simplify(sp.limit(g_rr_n.subs(r0, n / (2 * lam)), n, sp.oo))
print('(2.14) g_rho_rho in large-n limit :', g_rr)
g_rr_fin = sp.simplify(g_rr_n.subs(r0, n / (2 * lam)))
print('(2.14) g_rho_rho at finite n       :', g_rr_fin, '->',
      ', '.join(f'n={nn},lam*rho={x}: {float(g_rr_fin.subs({n: nn, lam: 1, rho: x})):.9f}'
                for nn in (10, 1000, 100000) for x in (0.3, 1.0, 2.5)))
print('(2.14) -g_tt Schwarz, String       :', sp.simplify((R - 1) / R - sp.tanh(lam * rho) ** 2),
      sp.simplify(R / (R - 1) - sp.coth(lam * rho) ** 2), '(differences from tanh^2, coth^2)')

out = {}
for name, a, phi in [('Schwarz rho>0', sp.tanh(lam * rho), -sp.log(sp.cosh(lam * rho))),
                     ('String  rho>0 (mirror of rho<0)', sp.coth(lam * rho), -sp.log(sp.sinh(lam * rho)))]:
    beta = sp.log(a)
    Phi = 2 * phi - beta
    H = sp.simplify(sp.diff(beta, rho))
    Pib = sp.simplify((-sp.diff(beta, rho) * sp.exp(-Phi)).rewrite(sp.exp))
    PiP = sp.simplify((sp.diff(Phi, rho) * sp.exp(-Phi)).rewrite(sp.exp))
    con = sp.simplify((sp.diff(Phi, rho) ** 2 - sp.diff(beta, rho) ** 2 - 4 * lam ** 2).rewrite(sp.exp))
    # Pi_Phi is printed as a multiple of lambda*cosh(2 lambda rho); d/drho is taken in the variable rho > 0
    # (the paper writes the string branch on rho < 0 as a mirror image, which flips the derivative signs)
    print(f'{name}: H = {sp.simplify(H.rewrite(sp.exp))}; Pi_beta = {Pib}; '
          f'Pi_Phi/(lambda cosh(2 lambda rho)) = {sp.simplify((PiP / (lam * sp.cosh(2 * lam * rho))).rewrite(sp.exp))}; '
          f'constraint (3.13) residual = {con}')
    # numeric spot check of H against (2.18) 2 lambda csch(2 lambda rho)
    val = {lam: 0.7, rho: 1.3}
    print('   H numeric vs +-2 lambda csch(2 lambda rho):', float(H.subs(val)),
          float((2 * lam / sp.sinh(2 * lam * rho)).subs(val)))
print('dimension: lambda = n/(2 r0) is [1/length]; Pi_beta = -lambda => k = lambda is [1/length] under (3.10)/(3.16)')

# ---- 2. numeric reflection ratio for eq. (3.27) ---------------------------------
def reflection(k, L=1.0, sign=+1, z0=1e-6, z1=4000.0):
    """sign=+1: tunnelling condition psi ~ e^{+ik Phi} at Phi->+inf (paper's J_{-ik}); sign=-1: J_{+ik}."""
    Phi0, Phi1 = np.log(2 * L / z0), np.log(2 * L / z1)
    def f(P, y):
        return [y[1], -(k ** 2 + 4 * L ** 2 * np.exp(-2 * P)) * y[0]]
    y0 = [np.exp(1j * sign * k * Phi0), 1j * sign * k * np.exp(1j * sign * k * Phi0)]
    if k == 0:
        y0 = [1.0 + 0j, 0j]
    s = solve_ivp(f, (Phi0, Phi1), y0, method='DOP853', rtol=1e-12, atol=1e-14)
    psi, dpsi_dPhi = s.y[0, -1], s.y[1, -1]
    z = 2 * L * np.exp(-s.t[-1])
    dpsi_dz = -dpsi_dPhi / z
    # psi = (A e^{iz} + B e^{-iz})/sqrt(z) with first-order Hankel correction (1 + i c/z), c = (4 nu^2 - 1)/8
    nu2 = -k ** 2
    c = (4 * nu2 - 1) / 8
    e, em = np.exp(1j * z), np.exp(-1j * z)
    fA = e * (1 + 1j * c / z) / np.sqrt(z)
    fB = em * (1 - 1j * c / z) / np.sqrt(z)
    dfA = (1j * e * (1 + 1j * c / z) - e * 1j * c / z ** 2) / np.sqrt(z) - 0.5 * fA / z
    dfB = (-1j * em * (1 - 1j * c / z) + em * 1j * c / z ** 2) / np.sqrt(z) - 0.5 * fB / z
    M = np.array([[fA, fB], [dfA, dfB]])
    A, B = np.linalg.solve(M, [psi, dpsi_dz])
    return abs(A) ** 2 / abs(B) ** 2

print('\n(3.38) numeric |Psi_-|^2/|Psi_+|^2 vs exp(-2 pi k)   [k dimensionless]')
for k in [0.0, 0.1, 0.3, 0.5, 1.0, 1.5]:
    r = reflection(k)
    ex = np.exp(-2 * np.pi * k)
    print(f'  k={k:4.2f}  numeric={r:.10e}  exp(-2pi k)={ex:.10e}  rel.diff={abs(r - ex) / ex:.2e}')
for L in [0.01, 1.0, 50.0]:
    print(f'  k=0.5, lambda-in-z={L:6.2f}: numeric={reflection(0.5, L=L):.10e} (lambda inside z does not change P)')
r = reflection(0.5, sign=-1)
print(f'  control, opposite boundary condition (J_+ik), k=0.5: {r:.6e}  vs exp(+pi)={np.exp(np.pi):.6e}')

# ---- 3. unit dependence ------------------------------------------------------
print('\nUnit dependence of P = exp(-2 pi lambda), lambda = n/(2 r0), same black hole n=100, r0=3 km:')
n_, r0_m = 100, 3000.0
for unit, scale in [('m', 1.0), ('km', 1e3), ('cm', 1e-2), ('units of r0', r0_m)]:
    lam_num = n_ / (2 * r0_m / scale)
    print(f'  lambda = {lam_num:.6g} per {unit:12s} -> 2 pi k = {2 * np.pi * lam_num:.6g}, P = {np.exp(-2 * np.pi * lam_num):.6e}')
