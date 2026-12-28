"""Extra: (a) a spatially uniform forcing f(t) does not change the k=1 coefficient of leapfrog;
(b) r=1.05 (CFL violated) growth of the k=1 projection by T=40, N=64."""
import numpy as np

def run(N, r, T, forcing, seed_noise=0.0, a=1.0):
    h = 2*np.pi/N; dt = r*h/a; y = np.arange(N)*h
    lap = lambda u: np.roll(u, -1) - 2*u + np.roll(u, 1)
    u0 = np.sin(y) + seed_noise*(-1.0)**np.arange(N)
    u1 = u0 + 0.5*r**2*lap(u0) + 0.5*dt**2*forcing(0.0)
    steps = int(round(T/dt))
    for m in range(1, steps):
        u0, u1 = u1, 2*u1 - u0 + r**2*lap(u1) + dt**2*forcing(m*dt)
    A = 2.0/N*np.sum(u1*np.sin(y)); B0 = u1.mean()
    return A, B0, steps*dt

for r in (0.5, 0.9, 1.0):
    for N in (32, 64):
        Af, B0, T = run(N, r, 2.5, lambda t: np.cos(3*t))
        A0, _, _ = run(N, r, 2.5, lambda t: 0.0)
        print(f"(a) r={r} N={N} T={T:.5f}: |A_forced-A_free|={abs(Af-A0):.2e}  k0 mean={B0:.6f} exact={(1-np.cos(3*T))/9:.6f}")
A, _, T = run(64, 1.05, 40.0, lambda t: 0.0)
print(f"(b) r=1.05 N=64 T={T:.4f} no seeded noise: |A_k1|={abs(A):.3e}")
G = abs(1-2*1.05**2) + np.sqrt((1-2*1.05**2)**2-1)
print(f"(b) max|G| at theta=pi for r=1.05: {G:.6f}; steps={int(round(40/(1.05*2*np.pi/64)))}")
