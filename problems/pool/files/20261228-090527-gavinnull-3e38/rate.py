"""Independent elastic DM-nucleus event count for the WSi SNSPD of
Griffin et al., PRL 135, 141803 (2025) / arXiv:2412.16283v1.

Standard dR/dE_R = (rho/m_chi) * m_N sigma_N c^2 /(2 mu_N^2) * F_med^2 F_N^2 * eta(v_min),
sigma_N = sigma_n A^2 mu_N^2/mu_n^2, eta computed by numerical integration
of the shifted, truncated Maxwell-Boltzmann (v0=230, ve=240, vesc=600 km/s).
Assumptions not fixed by the paper: WSi atomic ratio 1:1 (x_W), m_n=0.9389 GeV.
Usage: python rate.py
"""
import numpy as np
from scipy.integrate import quad

C = 2.99792458e10            # cm/s
KMS = 1e5                    # cm/s per km/s
V0, VE, VESC = 230 * KMS, 240 * KMS, 600 * KMS
RHO = 0.4                    # GeV/cm^3
U = 0.93149410242            # GeV
MN = 0.9389                  # GeV
HBARC_FM = 0.1973269804      # GeV fm
GEV_KG = 1.78266192e-27      # kg per GeV/c^2
MT = 4.3e-12                 # kg (4.3 ng)
T = 180 * 3600.0             # s
ETH = 0.73e-9                # GeV


def _speed_weight(v):
    """Integral over directions of exp(-|v+ve|^2/v0^2) with |v+ve|<vesc,
    returned as 2*pi*v^2*int dcos(...)  (unnormalised speed pdf)."""
    # w^2 = v^2+ve^2+2 v ve c ; c range where w<vesc
    cmax = min(1.0, (VESC**2 - v * v - VE * VE) / (2 * v * VE)) if v > 0 else 1.0
    if cmax < -1.0:
        return 0.0
    a = 2 * v * VE / V0**2
    base = np.exp(-(v * v + VE * VE) / V0**2)
    # int_{-1}^{cmax} exp(-a c) dc
    integ = (np.exp(a) - np.exp(-a * cmax)) / a
    return 2 * np.pi * v * v * base * integ


VMAX = VESC + VE
NORM = quad(_speed_weight, 0, VMAX, limit=400, epsabs=0)[0]


def eta(vmin):
    if vmin >= VMAX:
        return 0.0
    return quad(lambda v: _speed_weight(v) / v, vmin, VMAX,
                limit=400, epsabs=0)[0] / NORM          # s/cm


def helm2(q_gev, A):
    q = q_gev / HBARC_FM      # fm^-1
    if q == 0:
        return 1.0
    r = 1.14 * A ** (1 / 3)
    s = 0.9
    x = q * r
    j1 = np.sin(x) / x**2 - np.cos(x) / x
    return (3 * j1 / x * np.exp(-(q * s) ** 2 / 2)) ** 2


def events(mchi, sigma_n_cm2, xW=0.5, mediator="heavy"):
    """mediator: heavy (F^2=1), light4 (F^2=(q0/q)^4), light2 (F^2=(q0/q)^2)."""
    nuclei = [(183.85, xW), (28.09, 1 - xW)]
    msum = sum(A * n for A, n in nuclei)
    mu_n = mchi * MN / (mchi + MN)
    q0 = mchi * V0 / C
    tot = 0.0
    for A, n in nuclei:
        mN = A * U
        mu = mchi * mN / (mchi + mN)
        Emax = 2 * mu**2 * (VMAX / C) ** 2 / mN
        if Emax <= ETH:
            continue
        sigN = sigma_n_cm2 * A**2 * mu**2 / mu_n**2
        Nnuc = MT * (A * n / msum) / (mN * GEV_KG)

        def dRdE(E):
            q = np.sqrt(2 * mN * E)
            vmin = q / (2 * mu) * C
            f = {"heavy": 1.0, "light4": (q0 / q) ** 4,
                 "light2": (q0 / q) ** 2}[mediator]
            return (RHO / mchi) * sigN * mN * C**2 / (2 * mu**2) * f \
                * helm2(q, A) * eta(vmin)                  # 1/(s GeV) per nucleus
        val = quad(dRdE, ETH, Emax, limit=400, epsabs=0, epsrel=1e-9)[0]
        tot += Nnuc * val * T
    return tot


def kin_min_mass(A):
    mN = A * U
    lo, hi = 1e-4, 10.0
    for _ in range(200):
        m = np.sqrt(lo * hi)
        mu = m * mN / (m + mN)
        if 2 * mu**2 * (VMAX / C) ** 2 / mN > ETH:
            hi = m
        else:
            lo = m
    return hi


if __name__ == "__main__":
    print("4 counts / 180 h = %.4e s^-1; 6e-6 s^-1 x 180 h = %.3f counts"
          % (4 / T, 6e-6 * T))
    for lab, A in [("W", 183.85), ("Si", 28.09)]:
        print("kinematic min m_chi on %s: %.4f MeV" % (lab, kin_min_mass(A) * 1e3))
    sref = 1e-30
    for med in ("heavy", "light4", "light2"):
        for m in (0.02, 0.05, 0.1):
            print("%s m=%3.0f MeV: N(sigma=1e-30 cm2) = %.5e"
                  % (med, m * 1e3, events(m, sref, mediator=med)))
    n50 = events(0.05, sref)
    for b, mu_up in ((0, 9.76), (4, 5.76)):
        print("heavy 50 MeV x_W=0.5 b=%d mu_up=%.2f: sigma_UL = %.4e cm2"
              % (b, mu_up, sref * mu_up / n50))
    for x in (0.3, 0.7):
        print("x_W=%.1f heavy 50 MeV ratio to x_W=0.5: %.4f"
              % (x, events(0.05, sref, xW=x) / n50))
