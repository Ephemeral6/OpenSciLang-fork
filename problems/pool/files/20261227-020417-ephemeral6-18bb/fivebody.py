"""Independent coplanar 5-body check (Sun+J+S+U+N) with scipy DOP853, following the setup described in
legacy-b1836bb0a992 (Jacobi circular initial conditions, phases 0.3/1.9/4.1/5.4 rad, 1800 yr).
Averages: trapezoidal mean heliocentric distance on a 0.05 yr grid; mean motion from unwrapped heliocentric angle.
Usage: python fivebody.py [years] [rtol]
"""
import sys, math
import numpy as np
from scipy.integrate import solve_ivp

years = float(sys.argv[1]) if len(sys.argv) > 1 else 1800.0
rtol = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-12
GMs = 132712440041.279419
AU = 149597870.700; JY = 365.25 * 86400.0
K0 = 4 * math.pi**2 * AU**3 / (GMs * JY**2)
mu = 4 * math.pi**2 / K0
GM = [126712764.1, 37940584.8418, 5794556.4, 6836527.10058]
m = np.array([1.0] + [g / GMs for g in GM])
a0 = [0.0, 5.20248, 9.54150, 19.18798, 30.06953]
ph = [0.0, 0.3, 1.9, 4.1, 5.4]

# Jacobi circular IC: planet i on a circle about the barycentre of bodies 0..i-1, speed sqrt(mu*M_enc_incl/a)
pos = np.zeros((5, 2)); vel = np.zeros((5, 2))
for i in range(1, 5):
    Menc = m[:i].sum()
    cm = (m[:i, None] * pos[:i]).sum(0) / Menc
    cv = (m[:i, None] * vel[:i]).sum(0) / Menc
    v = math.sqrt(mu * (Menc + m[i]) / a0[i])
    c, s = math.cos(ph[i]), math.sin(ph[i])
    pos[i] = cm + a0[i] * np.array([c, s])
    vel[i] = cv + v * np.array([-s, c])
M = m.sum()
pos -= (m[:, None] * pos).sum(0) / M
vel -= (m[:, None] * vel).sum(0) / M

def rhs(t, y):
    P = y[:10].reshape(5, 2); V = y[10:]
    d = P[None, :, :] - P[:, None, :]           # d[i,j] = P_j - P_i
    r2 = (d**2).sum(-1); np.fill_diagonal(r2, 1.0)
    inv = r2**-1.5; np.fill_diagonal(inv, 0.0)
    A = mu * (d * (inv * m[None, :])[:, :, None]).sum(1)
    return np.concatenate([V, A.ravel()])

def energy(y):
    P = y[:10].reshape(5, 2); V = y[10:].reshape(5, 2)
    ke = 0.5 * (m * (V**2).sum(1)).sum()
    pe = 0.0
    for i in range(5):
        for j in range(i + 1, 5):
            pe -= mu * m[i] * m[j] / np.linalg.norm(P[j] - P[i])
    return ke + pe

y0 = np.concatenate([pos.ravel(), vel.ravel()])
dt = 0.05
tg = np.linspace(0.0, years, int(round(years / dt)) + 1)
sol = solve_ivp(rhs, (0, years), y0, method="DOP853", t_eval=tg, rtol=rtol, atol=1e-14)
Y = sol.y
E0, E1 = energy(Y[:, 0]), energy(Y[:, -1])
print(f"years={years} rtol={rtol} nfev={sol.nfev} |dE/E0|={abs((E1-E0)/E0):.2e}")
names = ["Jupiter", "Saturn", "Uranus", "Neptune"]
for k, nm in enumerate(names, start=1):
    dx = Y[2*k] - Y[0]; dy = Y[2*k+1] - Y[1]
    r = np.hypot(dx, dy)
    th = np.unwrap(np.arctan2(dy, dx))
    ravg = np.trapezoid(r, tg) / years
    n = (th[-1] - th[0]) / years
    kp = ((2 * math.pi / n)**2 / ravg**3 - 1) * 1e6
    print(f"{nm:8s} {kp:+10.2f} ppm")
