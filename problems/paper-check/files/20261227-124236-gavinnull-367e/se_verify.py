"""Independent recomputation of benchmark 2 of D'Eramo & Schmitz, arXiv:1904.07870v3.
m_phi = 10 GeV, Gamma_phi = 10 eV, phi_ini = 1e18 GeV. Eqs. (5)-(13) of the paper.
Usage: python se_verify.py   (numpy, scipy)
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import gamma as G, gammainc

MPl = 2.44e18; m = 10.0; Gam = 10e-9; phi0 = 1e18
g = 106.75                      # SM, constant above ~1e4 GeV (assumption)
T0 = 2.72548 * 8.617333e-14     # GeV
h2OmR = 4.2e-5; f0_h = 5.2e-19  # Hz
hbar = 6.582119569e-25          # GeV s
b = G(5/4) / G(3/2); aSD = aRD = 2/3; c = 1.07; dfac = 0.80

def closed(c=c, aRD=aRD, d=dfac, gs0=3.91, MPl=MPl, g=g, phi0=phi0, Gam=Gam):
    TSD = b**2 / aSD**1.5 * (5 / (36 * np.pi**2 * g))**0.25 * (phi0 / MPl)**2 * np.sqrt(m * MPl)
    TRD = np.sqrt(aRD / c) * (90 / (2 * np.pi**2 * g))**0.25 * np.sqrt(Gam * MPl)
    eta = 18 * aSD**3 * aRD / (b**4 * c) * Gam / m * (MPl / phi0)**4
    D = np.exp(c / 3) * d * eta**(1 / 6)
    # f0 * sqrt(Omega_R0) = (f0/h) * sqrt(h^2 Omega_R0); g_rho0 from rho_R0 = pi^2/30 g_rho0 T0^4
    # implied by h2OmR is not given, so use g_rho0 = 3.36 (assumption, enters as g_rho0^-1/2)
    grho0 = 3.36
    fRD = f0_h * np.sqrt(h2OmR / 0.5) * d * (gs0 / g)**(1/3) * (g / grho0)**0.5 * TRD / T0
    fSD = (np.exp(c) / eta)**(1/3) * fRD
    return dict(TSD=TSD, TRD=TRD, eta=eta, D=D, fRD=fRD, fSD=fSD)

def numeric(tau_s=3000.0, h_ini=1e3, gs0=3.91):
    eps = phi0 / MPl; gm = Gam / m
    # units: time 1/m, energy density m^2 phi0^2;  h = H/m = eps*sqrt((u+r)/3)
    def hub(u, r): return eps * np.sqrt((u + r) / 3)
    def rhs1(t, y):
        x, v, r, N = y
        u = 0.5 * (v * v + x * x); hh = hub(u, r)
        return [v, -(3 * hh + gm) * v - x, -4 * hh * r + gm * v * v, hh]
    r_ini = 3 * h_ini**2 / eps**2 - 0.5
    t_ini = 1 / (2 * h_ini)
    ev = lambda t, y: 0.5 * (y[1]**2 + y[0]**2) - y[2]
    ev.direction = 1
    s1 = solve_ivp(rhs1, [t_ini, tau_s], [1.0, 0.0, r_ini, 0.0], method='DOP853',
                   rtol=1e-11, atol=1e-14, events=ev, dense_output=True)
    x, v, r, N = s1.y[:, -1]; u = 0.5 * (v * v + x * x)
    # phase 2: averaged (dust) scalar, independent variable N = ln a; y = ln u, ln r, ln tau
    def rhs2(n, y):
        u, r, t = np.exp(y); hh = hub(u, r)
        return [-3 - gm / hh, -4 + gm * u / (r * hh), 1 / (hh * t)]
    ev2 = lambda n, y: y[1] - y[0]
    ev2.direction = 1
    s2 = solve_ivp(rhs2, [N, N + 40], [np.log(u), np.log(r), np.log(tau_s)], method='LSODA',
                   rtol=1e-11, atol=1e-13, events=ev2)
    Tof = lambda rr: (30 * rr * m**2 * phi0**2 / (np.pi**2 * g))**0.25  # GeV
    # SD crossing
    tSD, ySD = s1.t_events[0][0], s1.y_events[0][0]
    uS = 0.5 * (ySD[1]**2 + ySD[0]**2); rS = ySD[2]; NS = ySD[3]
    TSD = Tof(rS); kSD = np.exp(NS) * hub(uS, rS) * m
    # RD crossing
    NR = s2.t_events[0][0]; uR, rR, tR = np.exp(s2.y_events[0][0])
    TRD = Tof(rR); hR = hub(uR, rR); kRD = np.exp(NR) * hR * m
    # end state
    Ne = s2.t[-1]; ue, re, te = np.exp(s2.y[:, -1]); Te = Tof(re)
    aT_ini = 1.0 * Tof(r_ini); aT_end = np.exp(Ne) * Te
    D = aT_ini / aT_end
    conv = T0 / aT_end * (gs0 / g)**(1/3) / (2 * np.pi * hbar)   # comoving GeV -> Hz today
    return dict(TSD=TSD, TRD=TRD, D=D, fRD=kRD * conv, fSD=kSD * conv,
                Gam_t_RD=gm * tR, H_t_RD=hR * tR, u_end_over_r=ue / re,
                ln_a_RD_minus_switch=NR - N)

def c_analytic():
    # matter-like a ~ t^(2/3), rho_phi a^3 ~ exp(-Gt): rho_R = rho_phi  <=>  gamma(5/3,x) = x^(2/3) e^-x
    f = lambda x: gammainc(5/3, x) * G(5/3) - x**(2/3) * np.exp(-x)
    return brentq(f, 0.1, 5)

if __name__ == '__main__':
    paper = dict(TRD=5.4e4, TSD=1.7e8, D=7.9e-2, fRD=1.6e-3, fSD=4.9e-1)
    print('b =', b, ' c_analytic =', c_analytic())
    cf = closed()
    print('closed form (eqs 8-13):')
    for k in ['TRD', 'TSD', 'eta', 'D', 'fRD', 'fSD']:
        s = f'  {k:4s} {cf[k]:.4e}'
        if k in paper: s += f'   paper {paper[k]:.2e}  ratio {cf[k]/paper[k]:.4f}'
        print(s)
    for ts in [1000.0, 3000.0, 6000.0]:
        nm = numeric(tau_s=ts)
        print(f'numeric, switch at m t = {ts:g}:')
        for k, val in nm.items():
            s = f'  {k:22s} {val:.5g}'
            if k in paper: s += f'   paper {paper[k]:.2e}  ratio {val/paper[k]:.4f}'
            print(s)
    nm = numeric(); cf2 = closed(c=nm['Gam_t_RD'], aRD=nm['H_t_RD'])
    print('eq (9) with numeric Gamma t_RD, H t_RD:  TRD =', f"{cf2['TRD']:.4e}")
    cf3 = closed(); fRD54 = cf3['fRD'] * 5.4e4 / cf3['TRD']
    print('eqs (12),(13) with TRD = 5.4e4:  fRD =', f"{fRD54:.4e}", ' fSD =',
          f"{(np.exp(c)/cf3['eta'])**(1/3)*fRD54:.4e}")
    print('sensitivity gs0=3.93 (closed fRD):', f"{closed(gs0=3.93)['fRD']:.4e}")
    print('numeric h_ini = 1e4 check:', {k: f'{v:.5g}' for k, v in numeric(h_ini=1e4).items()})
    print('negative controls (closed form, one deliberate error each):')
    for name, kw in [('MPl=1.22e19', dict(MPl=1.22e19)), ('g=10.75', dict(g=10.75)),
                     ('Gamma=10 keV', dict(Gam=1e-5)), ('phi_ini=1e17', dict(phi0=1e17))]:
        r = closed(**kw)
        print(f'  {name:13s}', '  '.join(f'{k}={r[k]:.3g}({r[k]/paper[k]:.2f})' for k in paper))
