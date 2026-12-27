# Degree-s density response of a spheroidal singlet (m=0) by direct (r, theta) quadrature
# of a 3-D integrand, without Woodhouse (1980) angular-coefficient formulas.
# Usage:  python dkern.py [main|controls]      (TI=1 env var: transverse isotropy above 220 km depth)
#
# Energy (hydrostatic form; reproduces modes.py's radial functional exactly after angular
# integration):  2V = int [ kap div^2 + 2 mu d:d + rho( s.HessPhi0.s - grad(phi0).w ) + rho s.grad(phi1) ]
#   w = s div(s) - (s.grad)s ;  2T = int rho s.s
# Perturbation: drho = rho a(r) Y_s0, dkap = kap a Y_s0, dmu = mu a Y_s0 (fixed VP, VS),
#   dphi0 = Phi(r) Y_s0 from Poisson; d(rho s.grad phi1) -> 2 drho s.grad phi1.
#   d(omega^2) = (d2V - omega^2 d2T) / 2T ;  B = d nu(m=0) / int Y_l0^2 Y_s0 dOmega  (micro Hz)
# Switches in `drop` remove single terms (negative controls).
import sys, json, os
import numpy as np
from numpy.polynomial.legendre import leggauss
import modes as M

RC = 3480.0
CUTS = [RC + h for h in (100, 191, 200, 391, 491, 582, 591)]

def mesh(h_cmb=8.0, h_m=25.0, h_core=40.0):
    els = []
    for k, R in enumerate(M.REG):
        a, b = M.RBOT[k], R[0]
        cuts = [a, b]
        if k in (1, 2, 3):
            cuts = sorted(set([a, b] + [c for c in [3180., 3780., 4080.] + CUTS if a < c < b]))
        for a2, b2 in zip(cuts[:-1], cuts[1:]):
            mid = (a2 + b2) / 2
            h = h_cmb if 3180 <= mid <= 4080 else (h_core if mid < 3180 else h_m)
            n = max(1, int(np.ceil((b2 - a2) / h)))
            e = np.linspace(a2, b2, n + 1)
            els += [(e[i], e[i + 1], k) for i in range(n)]
    return els

def rho_mantle(r_m):
    return M.pv(M.REG[2][1], r_m / M.RE) * 1e3

def phi_s(r, s, r1, r2, sign=1.0):
    """Phi, Phi', Phi'' at radii r (m) for drho = rho(r) * 1_{[r1,r2]} * Y_s0 (unit a)"""
    xq, wq = leggauss(40)
    def integ(lo, hi, p):
        lo = np.clip(lo, r1, r2); hi = np.clip(hi, r1, r2)
        rr = (lo + hi)[..., None] / 2 + (hi - lo)[..., None] / 2 * xq
        return np.sum((hi - lo)[..., None] / 2 * wq * rho_mantle(rr) * rr**p, axis=-1)
    I1 = integ(np.full_like(r, r1), r, s + 2)
    I2 = integ(r, np.full_like(r, r2), 1 - s)
    c = -4 * np.pi * M.G / (2 * s + 1)
    Phi = c * (I1 / r**(s + 1) + r**s * I2)
    dPhi = c * (-(s + 1) * I1 / r**(s + 2) + s * r**(s - 1) * I2)
    inl = (r >= r1) & (r <= r2)
    drho = np.where(inl, rho_mantle(r), 0.0)
    d2Phi = 4 * np.pi * M.G * drho - 2 * dPhi / r + s * (s + 1) * Phi / r**2
    return sign * Phi, sign * dPhi, sign * d2Phi

def ylm0(l, mu):
    return M.legendre_norm(l, mu)   # Y, dY/dtheta, d2Y/dtheta2 (orthonormal)

def response(E, s, h1, h2, nth=64, drop=(), fixmod=False):
    """B (micro Hz per unit fractional density, Gaunt factor removed) for layer [h1,h2] km above CMB"""
    l = E.l; k = np.sqrt(l * (l + 1.0)); om = E.omega
    kap, mu = E.moduli(om)
    Ui, Vi, Pi, N = E.idx
    U, V, dU, dV = E.fields(E.x)
    J = np.array([(b - a) * 1e3 / 2 for (a, b, _) in E.els])[:, None]
    P = np.einsum('qj,ej->eq', M.LQ, E.x[Pi]); dP = np.einsum('qj,ej->eq', M.DQ, E.x[Pi]) / J
    r1, r2 = (RC + h1) * 1e3, (RC + h2) * 1e3
    r = E.r; rho = E.rho; g = E.g
    a = ((r >= r1) & (r <= r2)).astype(float)
    Phi, dPhi, d2Phi = phi_s(r, s, r1, r2, -1.0 if 'flip' in drop else 1.0)
    mu_t, wt = leggauss(nth); st = np.sqrt(1 - mu_t**2); cot = mu_t / st
    Y, Yt, Ytt = ylm0(l, mu_t)
    Z, Zt, Ztt = ylm0(s, mu_t)
    gam = 2 * np.pi * np.sum(wt * Y * Y * Z)
    X = lambda f: f[..., None]
    rr = X(r)
    sr = X(U) * Y; sth = X(V) / k * Yt
    Grr = X(dU) * Y; Grt = X(dV) / k * Yt
    Gtr = (X(U) * Yt - X(V) / k * Yt) / rr
    Gtt = (X(V) / k * Ytt + X(U) * Y) / rr
    Gpp = (X(U) * Y + X(V) / k * cot * Yt) / rr
    div = Grr + Gtt + Gpp
    ert = (Grt + Gtr) / 2
    dd = Grr**2 + Gtt**2 + Gpp**2 + 2 * ert**2 - div**2 / 3
    wr = sr * div - (sr * Grr + sth * Gtr)
    wth = sth * div - (sr * Grt + sth * Gtt)
    ss = sr**2 + sth**2
    gp = 4 * np.pi * M.G * X(rho) - 2 * X(g) / rr
    hess0 = gp * sr**2 + X(g) / rr * sth**2
    grav0 = hess0 - X(g) * wr
    gphi1 = X(dP) * Y * sr + X(P) / rr * Yt * sth
    # Hessian of dphi0 = Phi(r) Z(theta)
    Hrr = X(d2Phi) * Z
    Hrt = X(dPhi) * Zt / rr - X(Phi) * Zt / rr**2
    Htt = X(Phi) * Ztt / rr**2 + X(dPhi) * Z / rr
    Hpp = X(dPhi) * Z / rr + X(Phi) * cot * Zt / rr**2
    hess1 = Hrr * sr**2 + 2 * Hrt * sr * sth + Htt * sth**2      # s_phi = 0, so Hpp unused
    gdw = X(dPhi) * Z * wr + X(Phi) * Zt / rr * wth
    A = X(a) * Z
    el = 0 if fixmod else A * (X(kap) * div**2 + 2 * X(mu) * dd)
    terms = {
        'elastic': el,
        'rho_grav0': X(rho) * A * grav0,
        'rho_phi1': 2 * X(rho) * A * gphi1,
        'hess_dphi0': X(rho) * hess1,
        'w_dphi0': -X(rho) * gdw,
        'inertia': -om**2 * X(rho) * A * ss,
    }
    vol = E.w * r**2
    out = {}
    T2 = np.sum(rho * (U**2 + V**2) * vol)
    conv = 1e6 / (2 * om * 2 * np.pi * T2 * gam)
    for kname, f in terms.items():
        if kname in drop or isinstance(f, int):
            out[kname] = 0.0; continue
        out[kname] = float(np.sum(vol * (2 * np.pi * np.sum(wt * f, axis=-1))) * conv)
    out['B'] = sum(out[t] for t in terms)
    return out

def energy_check(E, nth=64):
    """2V/2T via the same 3-D integrand on the reference model (isotropic part only)"""
    l = E.l; k = np.sqrt(l * (l + 1.0)); om = E.omega
    kap, mu = E.moduli(om)
    Ui, Vi, Pi, N = E.idx
    U, V, dU, dV = E.fields(E.x)
    J = np.array([(b - a) * 1e3 / 2 for (a, b, _) in E.els])[:, None]
    P = np.einsum('qj,ej->eq', M.LQ, E.x[Pi]); dP = np.einsum('qj,ej->eq', M.DQ, E.x[Pi]) / J
    mu_t, wt = leggauss(nth); st = np.sqrt(1 - mu_t**2); cot = mu_t / st
    Y, Yt, Ytt = ylm0(l, mu_t)
    X = lambda f: f[..., None]; rr = X(E.r)
    sr = X(U) * Y; sth = X(V) / k * Yt
    Grr = X(dU) * Y; Grt = X(dV) / k * Yt
    Gtr = (X(U) * Yt - X(V) / k * Yt) / rr
    Gtt = (X(V) / k * Ytt + X(U) * Y) / rr
    Gpp = (X(U) * Y + X(V) / k * cot * Yt) / rr
    div = Grr + Gtt + Gpp; ert = (Grt + Gtr) / 2
    dd = Grr**2 + Gtt**2 + Gpp**2 + 2 * ert**2 - div**2 / 3
    wr = sr * div - (sr * Grr + sth * Gtr)
    gp = 4 * np.pi * M.G * X(E.rho) - 2 * X(E.g) / rr
    f = X(kap) * div**2 + 2 * X(mu) * dd + X(E.rho) * (gp * sr**2 + X(E.g) / rr * sth**2 - X(E.g) * wr) \
        + X(E.rho) * (X(dP) * Y * sr + X(P) / rr * Yt * sth)
    vol = E.w * E.r**2
    V2 = np.sum(vol * (2 * np.pi * np.sum(wt * f, axis=-1)))
    T2 = np.sum(E.rho * (U**2 + V**2) * vol)
    return V2 / T2, om**2

MODES = [('1S11', 11, 2347.537), ('1S12', 12, 2555.050), ('1S13', 13, 2766.234), ('1S14', 14, 2975.787),
         ('2S15', 15, 3240.876), ('2S16', 16, 3443.456), ('2S17', 17, 3657.411), ('2S25', 25, 5398.214),
         ('3S26', 26, 5620.477)]
LAYERS = [(0, 100), (100, 191), (191, 200), (200, 391), (391, 491), (491, 582), (582, 591)]

def gravity_pert(E, r1, r2, eps):
    xq, wq = leggauss(40)
    r = E.r
    hi = np.clip(r, r1, r2)
    rr = (r1 + hi)[..., None] / 2 + (hi - r1)[..., None] / 2 * xq
    dM = eps * np.sum((hi - r1)[..., None] / 2 * wq * 4 * np.pi * rho_mantle(rr) * rr**2, axis=-1)
    return E.g + M.G * dM / r**2

if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'main'
    hc = float(os.environ.get('HCMB', 8)); hm = float(os.environ.get('HM', 25))
    els = mesh(hc, hm)
    res = {}
    if what == 'main':
        for name, l, f0 in MODES:
            E = M.Earth(els); f = E.solve(l, f0)
            row = {'freq': f, 'frac': E.frac}
            for h1, h2 in LAYERS:
                row['%d-%d' % (h1, h2)] = response(E, 2, h1, h2)['B']
            res[name] = row
            print(name, '%.5f' % f, ' '.join('%.5f' % row['%d-%d' % L] for L in LAYERS), flush=True)
    elif what == 'controls':
        # (1) energy identity, (2) s=0 vs central FD (dispersion off), (3) negative controls
        for name, l, f0 in [MODES[0], MODES[5], MODES[7]]:
            E = M.Earth(els); f = E.solve(l, f0, disp=False)
            E.moduli_orig = E.moduli
            E.moduli = lambda om, disp=None, E=E: M.Earth.moduli(E, om, False)
            q, o2 = energy_check(E)
            row = {'freq_nodisp': f, 'energy_rel': q / o2 - 1}
            for h1, h2 in [(0, 100), (0, 391)]:
                r1, r2 = (RC + h1) * 1e3, (RC + h2) * 1e3
                B0 = response(E, 0, h1, h2)
                fd = {}
                for eps in (1e-4, -1e-4):
                    E2 = M.Earth(els)
                    m = (E2.r >= r1) & (E2.r <= r2)
                    E2.g = gravity_pert(E2, r1, r2, eps)
                    E2.rho = np.where(m, E2.rho * (1 + eps), E2.rho)
                    fd[eps] = E2.solve(l, f, disp=False, iters=2, win=0.002)
                dfd = (fd[1e-4] - fd[-1e-4]) / 2e-4
                key = '%d-%d' % (h1, h2)
                row['s0_' + key] = B0['B']; row['fd_' + key] = dfd
                for dr in ('w_dphi0', 'hess_dphi0', 'flip'):
                    row['s0_drop_%s_%s' % (dr, key)] = response(E, 0, h1, h2, drop=(dr,))['B']
                row['s0_fixmod_' + key] = response(E, 0, h1, h2, fixmod=True)['B']
                for dr in ('w_dphi0', 'hess_dphi0', 'flip'):
                    row['s2_drop_%s_%s' % (dr, key)] = response(E, 2, h1, h2, drop=(dr,))['B']
                row['s2_fixmod_' + key] = response(E, 2, h1, h2, fixmod=True)['B']
                row['s2_' + key] = response(E, 2, h1, h2)['B']
                row['s2_terms_' + key] = response(E, 2, h1, h2)
            res[name] = row
            print(name, json.dumps(row), flush=True)
    tag = os.environ.get('TAG', what + ('_ti' if M.USE_TI else '_iso'))
    json.dump(res, open('out_%s.json' % tag, 'w'), indent=1)
