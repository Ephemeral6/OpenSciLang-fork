"""Independent checks for Gao 2022 (Symmetry 14:191) related claims.
C1: von Neumann / CFL for the explicit 3-point leapfrog scheme of u_tt = a^2 u_yy (periodic).
C2: k=1 standing wave (Example 2, deterministic part sin y cos(a tau)) frequency error vs grid refinement.
C3: series in Eq. (24) vs the stated bound (1+2P+Q) exp(sqrt(L(1+K)) tau).
"""
import numpy as np
from mpmath import mp, mpf, cosh, sinh, exp, sqrt, nsum, factorial, inf

# ---------- C1: amplification factors ----------
def max_growth(r, nmodes=400):
    th = np.linspace(0, np.pi, nmodes)
    b = 1 - 2 * r**2 * np.sin(th / 2) ** 2      # G^2 - 2 b G + 1 = 0
    G = np.abs(np.concatenate([b + np.sqrt(b.astype(complex)**2 - 1), b - np.sqrt(b.astype(complex)**2 - 1)]))
    return G.max()

print("C1 von Neumann max|G| for leapfrog")
for r in [0.5, 0.9, 1.0, 1.0001, 1.01, 1.1]:
    print(f"  r={r:<7} max|G|={max_growth(r):.6f}")

def run_leapfrog(N, r, a=1.0, T=None, k=1):
    """periodic grid on [0, 2pi), u0 = sin(k y), ut0 = 0, exact = sin(k y) cos(a k t)"""
    h = 2 * np.pi / N
    dt = r * h / a
    y = np.arange(N) * h
    u0 = np.sin(k * y)
    lap = lambda u: np.roll(u, -1) - 2 * u + np.roll(u, 1)
    u1 = u0 + 0.5 * r**2 * lap(u0)          # second-order start with ut=0
    if T is None:
        T = 2 * np.pi
    nsteps = int(round(T / dt))
    um, uc = u0, u1
    for _ in range(nsteps - 1):
        um, uc = uc, 2 * uc - um + r**2 * lap(uc)
    t = nsteps * dt
    return np.max(np.abs(uc - np.sin(k * y) * np.cos(a * k * t))), np.max(np.abs(uc))

print("C1 direct run: blow-up test, N=64, T=200")
for r in [0.95, 1.0, 1.05]:
    # add tiny high-frequency perturbation to trigger instability
    N = 64; h = 2*np.pi/N; a=1.0; dt=r*h/a
    y = np.arange(N)*h
    u0 = np.sin(y) + 1e-12*(-1.0)**np.arange(N)
    lap = lambda u: np.roll(u, -1) - 2*u + np.roll(u, 1)
    um, uc = u0, u0 + 0.5*r**2*lap(u0)
    for _ in range(int(200/dt)):
        um, uc = uc, 2*uc - um + r**2*lap(uc)
    print(f"  r={r}: max|u| at T~200 = {np.max(np.abs(uc)):.3e}")

# ---------- C2: discrete dispersion for k=1 ----------
print("C2 discrete frequency error for k=1, a=1")
def omega_h(N, r, a=1.0, k=1):
    h = 2*np.pi/N; dt = r*h/a
    return (2/dt)*np.arcsin(r*np.sin(k*h/2))
for r in [0.25, 0.5, 0.8, 0.9]:
    errs = [abs(omega_h(N, r) - 1.0) for N in (16, 32, 64, 128)]
    ratios = [errs[i]/errs[i+1] for i in range(3)]
    print(f"  r={r}: err(N=16,32,64,128)=" + ", ".join(f"{e:.3e}" for e in errs)
          + "  ratios=" + ", ".join(f"{q:.4f}" for q in ratios)
          + f"  asym (r^2-1)h^2/24 @N=64: {(r**2-1)*(2*np.pi/64)**2/24:.3e}")
print("  r=1.0: err(N=16)=", abs(omega_h(16, 1.0)-1.0), "(exact dispersion)")
print("C2 time-domain run, error at T=2pi (sol. amplitude error)")
for r in [0.5]:
    es = [run_leapfrog(N, r)[0] for N in (32, 64, 128)]
    print(f"  r={r}: max err N=32,64,128: " + ", ".join(f"{e:.3e}" for e in es),
          " ratios:", ", ".join(f"{es[i]/es[i+1]:.4f}" for i in range(2)))

# ---------- C3: Eq. (24) ----------
mp.dps = 30
def series(P, Q, mu2, tau):
    mu2 = mpf(mu2); tau = mpf(tau)
    f = lambda n: (2*mu2**n*P/factorial(2*n)*tau**(2*n) + mu2**n*Q/factorial(2*n+1)*tau**(2*n+1)
                   + mu2**(n+1)*(1+P)/factorial(2*n+2)*tau**(2*n+2))
    return nsum(f, [0, inf])
def closed(P, Q, mu2, tau):
    mu = sqrt(mpf(mu2)); x = mu*tau
    return 2*P*cosh(x) + Q*sinh(x)/mu + (1+P)*(cosh(x)-1)
def bound(P, Q, mu2, tau):
    return (1+2*P+Q)*exp(sqrt(mpf(mu2))*tau)
print("C3 Eq.(24): S = series, B = (1+2P+Q) exp(sqrt(L(1+K)) tau)")
for (P, Q, mu2, tau) in [(1, 1, 1e-4, 10), (1, 1, 0.01, 10), (1, 1, 0.25, 10), (1, 1, 1, 10), (1, 1, 4, 3),
                          (0.5, 2, 0.04, 5), (1, 0.001, 1e-4, 10)]:
    S = series(P, Q, mu2, tau); C = closed(P, Q, mu2, tau); B = bound(P, Q, mu2, tau)
    print(f"  P={P} Q={Q} L(1+K)={mu2} tau={tau}: S={mp.nstr(S,10)} closed={mp.nstr(C,10)} B={mp.nstr(B,10)} S<=B? {S<=B}")
# per-term: Q-part alone vs Q e^{mu tau}
print("C3 Q-part: Q sinh(mu tau)/mu vs Q exp(mu tau), P-part (1+3P)cosh-(1+P) vs (1+2P) exp")
for mu2 in [1e-4, 0.01, 0.25, 0.81, 1, 4]:
    mu = sqrt(mpf(mu2)); x = mu*10
    print(f"  L(1+K)={mu2}, tau=10: sinh/mu={mp.nstr(sinh(x)/mu,8)}  exp={mp.nstr(exp(x),8)}")
