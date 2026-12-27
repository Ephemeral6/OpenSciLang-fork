"""Independent check of Dudas et al., PRD 101, 115029 (2020) = arXiv:2003.02846v2,
Eqs. (16)-(17), (29)-(32) and the internal consistency of Fig. 3.

Usage: python verify_eev.py fig3_digitized.tsv
Needs numpy and scipy (tested: Python 3.11.9, numpy 1.26.4, scipy 1.17.1).
fig3_digitized.tsv is produced by digitize_fig3.py from the arXiv PDF.
"""
import math
import sys

import numpy as np
from scipy import integrate

HBAR = 6.582119569e-25      # GeV s
KPC = 3.0856776e21          # cm
NA = 6.02214076e23

# ---------------- A. Eq. (16) -> Eq. (17) ----------------
MP, V, M2, M1 = 2.4e18, 246.0, 0.05e-9, 0.0   # GeV


def tau16(alpha, theta, ma):
    gam = alpha**2 * theta**2 * ma**3 * (M1 + M2) ** 2 / (192 * math.pi**3 * V**2 * MP**2)
    return HBAR / gam


t17 = tau16(1e-2, 1e-5, 1e9)
th_bench = 1e-5 * math.sqrt(t17 / 1e29) * (1e-2 / 5e-2)
print("A. Eq.(16) at alpha=1e-2, theta=1e-5, ma=1e9 GeV: tau = %.4g s (paper 5.5e28)" % t17)
print("   theta for tau=1e29 s, alpha=0.05, ma=1e9: %.4g (paper ~1.5e-6)" % th_bench)
print("   control: reduced M_P -> M_P=1.22e19 gives tau = %.3g s" % (t17 * (1.22e19 / 2.4e18) ** 2))
eq1 = HBAR * (MP / M2) ** 2 / 1.0
print("   Eq.(1) prefactor (M_P/m_nu)^2/(1 GeV) = %.4g s (paper ~1e33); at m=1e6 GeV: %.3g s" % (eq1, eq1 / 1e6))

# ---------------- B. flux, Eq. (29) ----------------
RS = 24.0  # kpc
# "printed": Eq.(28) of 2003.02846 and Eq.(4) of 1902.04584 as typeset, 1/[x(1+x^2)]
# "standard": the usual NFW form, 1/[x(1+x)^2]
PROFILE = "printed"


def nfw_shape(r):
    x = r / RS
    if PROFILE == "printed":
        return 1.0 / (x * (1 + x * x))
    return 1.0 / (x * (1 + x) ** 2)


def J(psi, R0, rmax):
    """line-of-sight integral of rho [GeV cm^-2] for angle psi from the GC"""
    norm = 0.3 / nfw_shape(R0)
    c = math.cos(psi)
    lmax = R0 * c + math.sqrt(rmax**2 - R0**2 * (1 - c * c))
    f = lambda l: nfw_shape(math.sqrt(max(R0 * R0 + l * l - 2 * R0 * l * c, 1e-30)))
    lc = max(R0 * c, 0.0)
    pts = [lc] if 0 < lc < lmax else None
    val, _ = integrate.quad(f, 0, lmax, points=pts, limit=400, epsabs=0, epsrel=1e-9)
    return norm * val * KPC


def flux_tables(R0, rmax, ma=1e9, tau=1e29):
    # J tabulated on a grid in psi, clustered near psi=0 (log-cusp)
    psis = np.concatenate([np.geomspace(1e-6, 0.05, 200), np.linspace(0.05, math.pi, 600)[1:]])
    Js = np.array([J(p, R0, rmax) for p in psis])
    # (i) full-sky integral of one neutrino per decay: D/(4 pi m tau)
    integrand = lambda p: np.interp(p, psis, Js) * math.sin(p)
    D = 2 * math.pi * integrate.quad(integrand, 0, math.pi, points=list(psis[::40]), limit=800)[0]
    tot = D / (4 * math.pi * ma * tau)
    # (ii) Ref.[51] Eq.(3),(5),(6): F = 2/(4 pi tau m) * J ; Phi(dec) = int F dRA ; <Phi> = mean over dec
    dgc = math.radians(-28.92)
    nd, nphi = 1441, 2880
    dec = (np.arange(nd) + 0.5) / nd * math.pi - math.pi / 2
    phi = (np.arange(nphi) + 0.5) / nphi * 2 * math.pi
    D_, P_ = np.meshgrid(dec, phi, indexing="ij")
    cpsi = np.sin(D_) * math.sin(dgc) + np.cos(D_) * math.cos(dgc) * np.cos(P_)
    psi = np.arccos(np.clip(cpsi, -1, 1))
    F = 2.0 / (4 * math.pi * tau * ma) * np.interp(psi, psis, Js)
    Phi_dec = F.sum(axis=1) * (2 * math.pi / nphi)
    mean_uniform = Phi_dec.mean()                               # mean over dec in [-90,90] deg
    sel = np.abs(np.degrees(dec)) <= 50
    mean_50 = Phi_dec[sel].mean()                                # mean over the plotted |dec|<=50 deg
    return tot, mean_uniform, mean_50


print("\nB. flux for ma=1 EeV, tau=1e29 s (paper Eq.(29): 1.6e-16 cm^-2 s^-1)")
print("   profile   R0[kpc] rmax[kpc]  full-sky D/(4pi m tau)   Ref51 <Phi> (dec avg, all)   (|dec|<=50)")
for PROFILE in ("printed", "standard"):
    for R0, rmax in [(8.0, 200), (8.33, 200), (8.5, 200), (8.33, 400)]:
        tot, mu, m50 = flux_tables(R0, rmax)
        print("   %-8s  %5.2f  %5.0f      %.4g                %.4g                   %.4g" % (
            PROFILE, R0, rmax, tot, mu, m50))
# positive control: uniform sphere radius 10 kpc, observer at centre -> D = 4 pi rho R
Dctrl = 4 * math.pi * 0.3 * 10 * KPC
print("   control (uniform, observer at centre, R=10 kpc): 4 pi rho R = %.5g GeV/cm^2; quad: %.5g" % (
    Dctrl, 4 * math.pi * integrate.quad(lambda l: 0.3, 0, 10)[0] * KPC))
# Ref.[51] Eq.(6): 1.6e-11 at tau=1e23 s, m=10 EeV -> scale to 1e29 s, 1 EeV
print("   Ref.[51] Eq.(6) rescaled to tau=1e29 s, m=1 EeV: %.3g" % (1.6e-11 * 1e23 / 1e29 * 10))
PHI0 = 1.6e-16

# ---------------- C. cross sections ----------------
P_CC = (-53.5, 2.66, -0.129, 0.00182)
P_NC = (-54.1, 2.65, -0.112, 0.00175)


def sig31(E_eV, p):
    x = math.log10(E_eV)
    return 10 ** sum(pi * x**i for i, pi in enumerate(p))


T3 = {"NC": (-1.826, -17.31, -6.448, 1.431, -18.61), "CC": (-1.826, -17.31, -6.406, 1.431, -17.91)}


def sig_connolly(E_GeV, ch):
    C0, C1, C2, C3, C4 = T3[ch]
    L = math.log(math.log10(E_GeV) - C0)
    return 10 ** (C1 + C2 * L + C3 * L * L + C4 / L)


TAB1 = {  # Connolly et al. Table I (nu N), E[GeV]: (CC, NC)
    1e8: (0.48e-32, 0.19e-32), 2.5e8: (0.67e-32, 0.27e-32), 6e8: (0.91e-32, 0.36e-32), 1e9: (1.1e-32, 0.43e-32),
    1e10: (2.2e-32, 0.90e-32),
}


def tab1_interp(E, k):
    xs = sorted(TAB1)
    for a, b in zip(xs, xs[1:]):
        if a <= E <= b:
            fa, fb = math.log(TAB1[a][k]), math.log(TAB1[b][k])
            t = (math.log(E) - math.log(a)) / (math.log(b) - math.log(a))
            return math.exp(fa + t * (fb - fa))


E = 5e17
print("\nC. cross sections at E = ma/2 = 5e17 eV")
print("   Eq.(31) CC coefficients: %.3g cm^2 ; NC coefficients: %.3g cm^2" % (sig31(E, P_CC), sig31(E, P_NC)))
print("   Connolly Table III param: CC %.3g, NC %.3g" % (sig_connolly(5e8, "CC"), sig_connolly(5e8, "NC")))
print("   Connolly Table I log-interp: CC %.3g, NC %.3g" % (tab1_interp(5e8, 0), tab1_interp(5e8, 1)))
print("   control Table III vs Table I:", ", ".join(
    "%.0e GeV CC %.3f NC %.3f" % (e, sig_connolly(e, "CC") / v[0], sig_connolly(e, "NC") / v[1]) for e, v in TAB1.items()))

# ---------------- D. Eq. (32) ----------------
NTAR = 1e15 * 0.92 * NA
TEXP = 3142.5 * 86400
print("\nD. Eq.(32): N_target = %.4g, T = %.5g s" % (NTAR, TEXP))
K = PHI0 * NTAR * TEXP
for lab, s in [("sigma=2.6e-33 (Eq.32 normalisation)", 2.6e-33),
               ("Eq.(31) NC fit", sig31(E, P_NC)),
               ("Connolly CC (Table III)", sig_connolly(5e8, "CC")),
               ("Connolly NC (Table III)", sig_connolly(5e8, "NC")),
               ("Connolly CC+NC", sig_connolly(5e8, "CC") + sig_connolly(5e8, "NC"))]:
    print("   N(tau=1e29, ma=1EeV) with %-36s = %.4f" % (lab, K * s))
print("   sigma needed for N=0.2 with Phi=1.6e-16: %.3g cm^2" % (0.2 / K))
print("   negative control: Eq.(30) as printed (no flux) has units cm^2 s; value = %.3g" % (NTAR * TEXP * 2.6e-33))

# ---------------- E. Fig. 3 internal consistency ----------------
rows = {}
with open(sys.argv[1], encoding="utf-8-sig") as fh:
    next(fh)
    for line in fh:
        c = line.split("\t")
        rows.setdefault(c[0], []).append((float(c[3]), float(c[4])))
g = np.array(rows["green_region_boundary"])
g = g[(g[:, 0] > 1.2e6) & (g[:, 0] < 9e10) & (g[:, 1] < 1e5)]
# green boundary = tau(theta, m) = 4e17 s : fit log theta = a + b log m
b, a = np.polyfit(np.log10(g[:, 0]), np.log10(g[:, 1]), 1)
print("\nE. Fig. 3: green boundary slope d log theta / d log m = %.4f (Eq.16: -1.5)" % b)
thg = lambda m: 10 ** (a + b * math.log10(m))
star = rows["star_center"][0]
tau_star = 4e17 * (thg(star[0]) / star[1]) ** 2
print("   star at m=%.4g GeV, theta=%.4g; tau implied by figure's own green line: %.3g s" % (star[0], star[1], tau_star))
print("   theta at m=1e9 for tau=4e17 s: figure %.4g ; Eq.(16) %.4g" % (
    thg(1e9), th_bench * math.sqrt(1e29 / 4e17)))
print("   m[GeV]    N(1e29s,1EeV-scaled) implied by N=1 line | N=10 line | 0.2*sigNC31/2.6e-33*(1e9/m) | Phi*Nt*T*sigma: NC31  ConnCC  ConnNC")
n1 = np.array(rows["N1_solid_blue"])
n10 = np.array(rows["N10_dashed_blue"])
for m in [1e6 * 1.5, 1e7, 1e8, 1e9, 1e10, 1e11 * 0.9]:
    th1 = 10 ** np.interp(math.log10(m), np.log10(n1[:, 0]), np.log10(n1[:, 1]))
    th10 = 10 ** np.interp(math.log10(m), np.log10(n10[:, 0]), np.log10(n10[:, 1]))
    tau1 = 4e17 * (thg(m) / th1) ** 2          # tau on the N=1 line
    tau10 = 4e17 * (thg(m) / th10) ** 2        # tau on the N=10 line
    # N at tau=1e29 s for that m: N = 1 * tau1/1e29 ; from N=10 line: 10*tau10/1e29
    s31 = sig31(m / 2 * 1e9, P_NC)
    pred02 = 0.2 * (1e9 / m) * s31 / 2.6e-33
    ph = PHI0 * (1e9 / m) * NTAR * TEXP
    print("   %.2e   %.4f                             | %.4f    | %.4f                     | %.4f  %.4f  %.4f" % (
        m, tau1 / 1e29, 10 * tau10 / 1e29, pred02, ph * s31, ph * sig_connolly(m / 2, "CC"),
        ph * sig_connolly(m / 2, "NC")))
