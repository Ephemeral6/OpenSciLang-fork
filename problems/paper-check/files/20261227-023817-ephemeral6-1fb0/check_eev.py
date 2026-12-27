"""Independent recomputation of selected numbers in Dudas et al., PRD 101, 115029 (2020).
Usage: python -I check_eev.py      (standard library only)"""
import math
HBAR = 6.582119569e-25      # GeV s
MP, V = 2.4e18, 246.0       # GeV (footnote 1; text p.3)
out = []; P = out.append

# ---- A. Eq. (16)/(17) lifetime normalisation ----
def gamma_h(alpha, theta, m, m1=0.0, m2=0.05e-9, Mp=MP):
    return alpha**2 * theta**2 * m**3 * (m1 + m2)**2 / (192 * math.pi**3 * V**2 * Mp**2)
def tau(alpha, theta, m, **k):
    return HBAR / gamma_h(alpha, theta, m, **k)
P("== A. Eq.(17) prefactor ==")
P(f"tau(alpha=1e-2, theta=1e-5, m=1e9 GeV) = {tau(1e-2,1e-5,1e9):.3e} s   (paper 5.5e28)")
P(f"  with M_P = 2.435e18: {tau(1e-2,1e-5,1e9,Mp=2.435e18):.3e} s")
P(f"  neg. control 64 pi^3 instead of 192 pi^3: {tau(1e-2,1e-5,1e9)/3:.3e} s")
P(f"  neg. control non-reduced M_P = 1.22e19: {tau(1e-2,1e-5,1e9,Mp=1.22e19):.3e} s")
P(f"  neg. control hbar omitted (GeV^-1 read as s): {tau(1e-2,1e-5,1e9)/HBAR:.3e}")
def theta_for(t, alpha, m):
    return 1e-5 * math.sqrt(tau(alpha, 1e-5, m) / t)
for a in (5e-1, 5e-2, 5e-3):
    P(f"theta for tau=1e29 s, alpha={a:g}, m=1e9 GeV: {theta_for(1e29,a,1e9):.3e}  (paper benchmark alpha=5e-2: 1.5e-6)")
P(f"  if Z channel (equal width, m1<<m2) were added: theta = {theta_for(1e29,5e-2,1e9)/math.sqrt(2):.3e}")

P(f"Eq.(12) coefficient sqrt2*m2/v = {math.sqrt(2)*0.05e-9/V:.3e} (paper 2.9e-13)")
P(f"footnote 2: 4e17 s = {4e17/HBAR:.2e} GeV^-1 (paper ~6.5e41); 13.8 Gyr = {13.8e9*3.15576e7:.3e} s = {13.8e9*3.15576e7/HBAR:.2e} GeV^-1; 1e29 s = {1e29/HBAR:.2e} GeV^-1 (paper ~1e53)")
# ---- B. Eq. (1) and the '~1 PeV' sentence ----
P("\n== B. Eq.(1) ==")
c1 = (MP / 0.05e-9)**2 / 1.0 * HBAR
P(f"(M_P/m_nu)^2 / (1 GeV) = {c1:.3e} s  (paper ~1e33 s)")
for m in (1e4, 1e6, 1e9):
    P(f"  Eq.(1) at m = {m:.0e} GeV: {c1/m:.2e} s ;  Eq.(17) (alpha=1e-2, theta=1e-5) at same m: {tau(1e-2,1e-5,m):.2e} s")
P(f"  mass at which Eq.(1) equals 1e29 s: {c1/1e29:.3e} GeV")

# ---- C. Eq. (29) flux from NFW ----
P("\n== C. Eq.(29) all-sky flux ==")
KPC = 3.0857e21
def nfw(r, rs=24.0): x = r / rs; return 1.0 / (x * (1 + x)**2)
def D_factor(Rsun, rs=24.0, rho_sun=0.3, rmax=200.0, npsi=400, nl=4000):
    norm = rho_sun / nfw(Rsun, rs)
    tot = 0.0
    for i in range(npsi):                   # psi in (0, pi), midpoint in cos(psi)
        c = -1 + (i + 0.5) * 2.0 / npsi
        lmax = Rsun * c + math.sqrt(rmax**2 - Rsun**2 * (1 - c*c))
        # substitution l = lmax * u^2 to resolve the cusp near psi->0
        s = 0.0
        for j in range(nl):
            u = (j + 0.5) / nl; l = lmax * u * u
            r = math.sqrt(Rsun**2 + l*l - 2*Rsun*l*c)
            s += nfw(max(r, 1e-6), rs) * 2 * lmax * u / nl
        tot += s * (2.0 / npsi) * 2 * math.pi
    return tot * norm * KPC                 # GeV cm^-2 (integrated over 4 pi sr)
m_DM, tau_DM = 1e9, 1e29
for Rs in (8.0, 8.33, 8.5):
    D = D_factor(Rs)
    P(f"R_sun={Rs}: D = {D:.3e} GeV cm^-2;  total flux D/(4pi m tau) = {D/(4*math.pi)/(m_DM*tau_DM):.3e} cm^-2 s^-1;"
      f"  per-sr sky average D/(16pi^2 m tau) = {D/(16*math.pi**2)/(m_DM*tau_DM):.3e} cm^-2 s^-1 sr^-1;"
      f"  neg. control (4pi dropped) D/(m tau) = {D/(m_DM*tau_DM):.3e}")
P("  [isotropic decays: dPhi/dOmega = (1/4pi) int rho dl/(m tau); total flux integrates this over 4pi sr]")
P("  positive control: uniform rho=0.3 GeV/cm3 to 10 kpc gives D = 4pi*0.3*10kpc = %.3e" % (4*math.pi*0.3*10*KPC))

# ---- D. Eq. (31) cross sections ----
P("\n== D. Eq.(31) as printed, and Connolly et al. 2011 ==")
pCC = (-53.5, 2.66, -0.129, 0.00182)
pNC = (-54.1, 2.65, -0.112, 0.00175)
def eq31(p, E_eV):
    x = math.log10(E_eV); return 10 ** sum(pi * x**i for i, pi in enumerate(p))
for E in (1e16, 5e17, 1e18, 5e18):
    P(f"E={E:.0e} eV: printed-CC {eq31(pCC,E):.3e}, printed-NC {eq31(pNC,E):.3e} cm2")
def ctw(E_GeV, C2, C4, C0=-1.826, C1=-17.31, C3=1.431):
    L = math.log(math.log10(E_GeV) - C0)
    return 10 ** (C1 + C2*L + C3*L*L + C4/L)
CC = lambda E: ctw(E, -6.406, -17.91); NC = lambda E: ctw(E, -6.448, -18.61)
P("CTW Table III (C0,C1,C3 shared by CC and NC) positive control vs CTW Table I:")
for E, tcc, tnc in ((1e8, 0.48e-32, 0.19e-32), (6e8, 0.91e-32, 0.36e-32), (1e9, 0.11e-31, 0.43e-32), (1e10, 0.22e-31, 0.9e-32)):
    P(f"  E={E:.0e} GeV: CC {CC(E):.3e} (table {tcc:.2e}), NC {NC(E):.3e} (table {tnc:.2e})")
E = 5e8
P(f"CTW at m_a/2 = 5e8 GeV: CC {CC(E):.3e}, NC {NC(E):.3e}, CC+NC {CC(E)+NC(E):.3e}")
# loglog interpolation of Table I between 2.5e8 and 6e8
def lli(x, x0, y0, x1, y1): return 10 ** (math.log10(y0) + (math.log10(x)-math.log10(x0))*(math.log10(y1)-math.log10(y0))/(math.log10(x1)-math.log10(x0)))
P(f"CTW Table I log-log interpolated at 5e8: CC {lli(5e8,2.5e8,0.67e-32,6e8,0.91e-32):.3e}, NC {lli(5e8,2.5e8,0.27e-32,6e8,0.36e-32):.3e}")

# ---- E. Eq. (30)/(32) event number ----
P("\n== E. Eq.(32) prefactor 0.2 ==")
NA = 6.02214076e23
targets = 1e15 * 0.92 * NA              # nucleons in 1 km^3 of ice (rho*N_A per gram ~ nucleons)
T = 3142.5 * 86400
P(f"targets = {targets:.3e}, T = {T:.4e} s")
def N(sigma, flux): return targets * T * sigma * flux
base = N(2.6e-33, 1.6e-16)
P(f"N with sigma=2.6e-33, Phi=1.6e-16 (Eq.29 as total flux): {base:.4f}  (paper 0.2); ratio 0.2/N = {0.2/base:.3f}")
P(f"  sigma = CTW CC(5e8): {N(CC(5e8),1.6e-16):.4f};  CTW CC+NC: {N(CC(5e8)+NC(5e8),1.6e-16):.4f};  CTW NC: {N(NC(5e8),1.6e-16):.4f}")
P(f"  Phi taken per sr and multiplied by 4 pi: {base*4*math.pi:.4f};  by 2 pi (one hemisphere): {base*2*math.pi:.4f};  by pi: {base*math.pi:.4f}")
P(f"  per H2O molecule (N_A/18 per g): {base/18:.5f};  2 neutrinos per decay: {2*base:.4f}")
P(f"  neg. control: Eq.(30) literally without flux = {targets*T*2.6e-33:.3e} (dimension cm^2 s, not a count)")
print("\n".join(out))
