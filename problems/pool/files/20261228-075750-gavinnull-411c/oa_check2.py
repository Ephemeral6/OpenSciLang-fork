# Supplementary runs (own code): eps = 0.01 on the OA lattice; and Cauchy frequencies gamma = 0.05
# (200 frequency quantiles x 50 OA-lattice phases, R0 = 1/2, w0 = 1, eps = 0.1), compared with R0*exp(-gamma t).
import numpy as np
from scipy.integrate import solve_ivp

def rhs(t, x, w, eps):
    Z = np.exp(1j * x).mean()
    return w + eps * np.imag(1j * Z * np.exp(-1j * x))

def oa_lattice(n, R0):
    psi = 2 * np.pi * (np.arange(n) + 0.5) / n
    return np.angle((np.exp(1j * psi) + R0) / (1 + R0 * np.exp(1j * psi)))

N, R0 = 200, 0.5
for eps in (0.01, 0.1):
    ts = np.linspace(0, 200, 20001)
    s = solve_ivp(rhs, (0, 200), oa_lattice(N, R0), t_eval=ts, args=(np.ones(N), eps),
                  method="DOP853", rtol=1e-12, atol=1e-12)
    Z = np.exp(1j * s.y).mean(axis=0)
    Om = np.polyfit(ts, np.unwrap(np.angle(Z)), 1)[0]
    print(f"eps={eps}: Omega={Om:.10f} theory={1 + eps * 1.25 / 2:.10f} T/T0={1 / Om:.10f} |R-0.5|max={np.abs(np.abs(Z) - 0.5).max():.1e}")

NW, NP, g = 200, 50, 0.05
wq = 1 + g * np.tan(np.pi * ((np.arange(NW) + 0.5) / NW - 0.5))
w = np.repeat(wq, NP)
x0 = np.tile(oa_lattice(NP, R0), NW)
ts = np.arange(0, 10.001, 2.0)
s = solve_ivp(rhs, (0, 10), x0, t_eval=ts, args=(w, 0.1), method="DOP853", rtol=1e-10, atol=1e-10)
for t, col in zip(ts, s.y.T):
    print(f"gamma=0.05 grid: t={t:4.1f} |Z|={abs(np.exp(1j * col).mean()):.6f} R0exp(-gt)={R0 * np.exp(-g * t):.6f}")
