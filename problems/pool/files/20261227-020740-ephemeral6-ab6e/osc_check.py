"""Independent numerical check of legacy-5d0d6f04461e (Hsueh et al., Entropy 24, 1163, 2022)."""
import numpy as np
from numpy.polynomial.hermite import hermval

import sys
L, N = (float(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (40.0, 8192)
x = (np.arange(N) - N//2)*(L/N); dx = L/N
k = 2*np.pi*np.fft.fftshift(np.fft.fftfreq(N, d=dx)); dk = k[1]-k[0]

def hermite_functions(nmax, y):
    """normalised phi_n(y), n = 0..nmax, by the stable three-term recurrence"""
    P = np.zeros((nmax+1, y.size))
    P[0] = np.pi**-0.25*np.exp(-y*y/2)
    if nmax >= 1: P[1] = np.sqrt(2)*y*P[0]
    for n in range(2, nmax+1):
        P[n] = np.sqrt(2/n)*y*P[n-1] - np.sqrt((n-1)/n)*P[n-2]
    return P

NMAX = 160
PHI = hermite_functions(NMAX, x)

def momentum_density(psi_x):
    # psi(k) = (2 pi)^(-1/2) * int psi(x) exp(-ikx) dx   (exp(-ikx) kernel as in Eq. (10))
    ph = np.exp(-1j*k*x[0])
    psik = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(psi_x)))  # samples centred at x=0 index N//2
    psik = psik*dx/np.sqrt(2*np.pi)
    return np.abs(psik)**2

def shannon(p, d):
    q = p[p > 1e-300]
    return -np.sum(q*np.log(q))*d

def evolve(c, theta, energy=lambda m: m + 0.5):
    m = np.arange(c.size)
    return (c*np.exp(-1j*energy(m)*theta)) @ PHI

def expand(psi0):
    c = PHI @ psi0 * dx
    return c, 1 - np.sum(np.abs(c)**2)

def H_analytic(lam):
    u = x  # alpha = 0, l = 1
    p0 = hermite_functions(3, u)
    p = (p0[0]**2 + p0[3]**2)/2 + lam*p0[0]*p0[3]
    return shannon(np.maximum(p, 0), dx)

out = []
P = out.append
thetas = np.linspace(0, np.pi/3, 61)
P(f"grid N={N}, L={L}, NMAX={NMAX}")
# controls on transform: single Gaussian
c, res = expand(hermite_functions(0, x)[0])
p = momentum_density(evolve(c, 0.3))
P(f"ground state: norm in k = {np.sum(p)*dk:.12f}, S_p = {shannon(p, dk):.12f}, 0.5 ln(pi e) = {0.5*np.log(np.pi*np.e):.12f}")

for x0 in (0.0, 3.0):
    ph = hermite_functions(3, x - x0)
    psi0 = (ph[0] + ph[3])/np.sqrt(2)
    c, res = expand(psi0)
    P(f"\n== superposition |0>+|3>, common displacement xbar(0) = {x0} (alpha = {x0/np.sqrt(2):.4f}); expansion norm residual {res:.2e}")
    S = []; dev_minus = []; dev_plus = []
    for th in thetas:
        pk = momentum_density(evolve(c, th))
        s = shannon(pk, dk); S.append(s)
        dev_minus.append(abs(s - H_analytic(-np.sin(3*th))))
    S = np.array(S)
    d = np.diff(S)
    P(f"S_p(0)={S[0]:.10f}  S_p(pi/6)={S[30]:.10f}  S_p(pi/3)={S[60]:.10f}")
    P(f"strictly decreasing on [0,pi/6]: {bool(np.all(d[:30] < 0))}; strictly increasing on [pi/6,pi/3]: {bool(np.all(d[30:] > 0))}")
    P(f"max |S_p(theta) - H(-sin 3theta)| = {max(dev_minus):.2e}  (H even, so sign convention not testable here)")
    P(f"max |S_p(theta) - S_p(pi/3 - theta)| = {np.max(np.abs(S - S[::-1])):.2e}")
    # mixture
    c0, _ = expand(ph[0]); c3, _ = expand(ph[3])
    Sm = [shannon(0.5*momentum_density(evolve(c0, th)) + 0.5*momentum_density(evolve(c3, th)), dk) for th in thetas]
    P(f"equal-weight mixture: S_p range over theta = {max(Sm)-min(Sm):.2e}, value {Sm[0]:.10f}")
    if x0 == 0:
        S_alpha0 = S
    else:
        P(f"max |S_p(alpha) - S_p(alpha=0)| = {np.max(np.abs(S - S_alpha0)):.2e}")

# sign of the cross term under exp(-ikx): compare density at k = +sqrt(3)/2 at theta = pi/6
ph = hermite_functions(3, x); c, _ = expand((ph[0]+ph[3])/np.sqrt(2))
pk = momentum_density(evolve(c, np.pi/6))
f0 = hermite_functions(3, k)
for lam, lab in ((-1, "Eq.(19) i^n: lambda=-sin3theta=-1"), (+1, "(-i)^n: lambda=+1")):
    model = (f0[0]**2 + f0[3]**2)/2 + lam*f0[0]*f0[3]
    P(f"theta=pi/6 density vs model [{lab}]: max abs diff = {np.max(np.abs(pk - model)):.2e}")

# analytic H(lambda): even and strictly decreasing in |lambda|
lams = np.linspace(0, 1, 101)
Hs = np.array([H_analytic(l) for l in lams]); Hn = np.array([H_analytic(-l) for l in lams])
P(f"\nH(lambda): even max|H(l)-H(-l)| = {np.max(np.abs(Hs-Hn)):.2e}; strictly decreasing on [0,1]: {bool(np.all(np.diff(Hs) < 0))}; "
  f"H(0)={Hs[0]:.10f}, H(1)={Hs[-1]:.10f}")

# von Neumann entropies
rho_pure = np.outer([1, 1], [1, 1])/2.0; rho_mix = np.diag([0.5, 0.5])
for nm, r in (("pure", rho_pure), ("mixture", rho_mix)):
    ev = np.linalg.eigvalsh(r); ev = ev[ev > 1e-15]
    P(f"von Neumann {nm}: {-np.sum(ev*np.log(ev)):.12f}  (ln 2 = {np.log(2):.12f})")

# integer witness
for e in (0, 1, 2):
    lam = e - 1
    out_pts = []
    for u in (np.sqrt(3)/2, -np.sqrt(3)/2):
        r = (2*u**3 - 3*u)/np.sqrt(3)
        out_pts.append(32*((1 + r*r)/2 + lam*r))
    P(f"witness e={e}: 32 p/phi0^2 at u=+-sqrt3/2 = ({out_pts[0]:.12f}, {out_pts[1]:.12f}); record (49-24e, 1+24e) = ({49-24*e}, {1+24*e})")

# negative controls
P("\n== negative controls ==")
ph = hermite_functions(3, x); c, _ = expand((ph[0]+ph[3])/np.sqrt(2))
Sbad = np.array([shannon(momentum_density(evolve(c, th, energy=lambda m: (m+1)**2/2)), dk) for th in thetas])
db = np.diff(Sbad)
P(f"anharmonic phases (m+1)^2/2: dec on [0,pi/6]={bool(np.all(db[:30]<0))}, inc on [pi/6,pi/3]={bool(np.all(db[30:]>0))}, "
  f"max|S - H(-sin3theta)|={max(abs(s - H_analytic(-np.sin(3*t))) for s, t in zip(Sbad, thetas)):.2e}")
c2, _ = expand((ph[0] + hermite_functions(2, x)[2])/np.sqrt(2))
S02 = np.array([shannon(momentum_density(evolve(c2, th)), dk) for th in np.linspace(0, np.pi, 121)])
P(f"|0>+|2>: S(0)-S(pi/3) = {S02[0]-S02[40]:.3e}, S(0)-S(pi/2) = {S02[0]-S02[60]:.3e}, S(0)-S(pi) = {S02[0]-S02[120]:.3e}")
print("\n".join(out))
