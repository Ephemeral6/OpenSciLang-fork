# Independent check: Pikovsky (2026) eq. (13), N identical oscillators (gamma = 0),
# omega0 = 1, eps = 1/10, initial phases on the Ott-Antonsen manifold with R = 1/2.
# dx_k/dt = omega_k + (eps/N) sum_j cos(x_j - x_k) = omega_k + eps*R*cos(Theta - x_k)
import numpy as np
from scipy.integrate import solve_ivp

N, w0, eps, R0 = 200, 1.0, 0.1, 0.5
T = 400.0

def rhs(t, x, w):
    Z = np.exp(1j * x).mean()
    return w + eps * np.imag(1j * Z * np.exp(-1j * x))

def run(x0, w, label, pred=None):
    ts = np.linspace(0, T, 40001)
    sol = solve_ivp(rhs, (0, T), x0, t_eval=ts, args=(w,), method="DOP853",
                    rtol=1e-12, atol=1e-12)
    Z = np.exp(1j * sol.y).mean(axis=0)
    R = np.abs(Z)
    Th = np.unwrap(np.angle(Z))
    Om = np.polyfit(ts, Th, 1)[0]               # least-squares collective frequency
    Om_end = (Th[-1] - Th[0]) / T
    indiv = (sol.y[:, -1] - sol.y[:, 0]) / T     # mean individual frequencies
    print(f"{label}: R0={R[0]:.6f} Rmin={R.min():.6f} Rmax={R.max():.6f} "
          f"Omega_fit={Om:.10f} Omega_endpoints={Om_end:.10f} "
          f"indiv_mean={indiv.mean():.10f} indiv_range=[{indiv.min():.6f},{indiv.max():.6f}]"
          + (f" pred={pred:.10f} diff={Om - pred:.2e}" if pred is not None else ""))
    return Om

# (a) Moebius image of N equally spaced points: exact wrapped-Cauchy (OA) state up to O(R0^N)
psi = 2 * np.pi * (np.arange(N) + 0.5) / N
z = (np.exp(1j * psi) + R0) / (1 + R0 * np.exp(1j * psi))
xa = np.angle(z)
pred = w0 + eps * (1 + R0**2) / 2
print("theory Omega =", pred, " 17/16 =", 17 / 16)
run(xa, np.full(N, w0), "(a) OA-lattice, eps=0.1", pred)

# negative control 1: eps = 0 -> Omega should be omega0 = 1, not 17/16
eps_save = eps; eps = 0.0
run(xa, np.full(N, w0), "(neg1) eps=0", 1.0)
eps = eps_save

# negative control 2: literal middle expression of printed eq. (16) with H = eps Z gives
# dZ/dt = i w0 Z + (eps^2/2) Z (1 - |Z|^2): Theta' = w0 = 1, R grows. Simulation must not match it.
print("(neg2) middle-expression prediction: Omega = 1.0, dR/dt(0) =", eps**2 / 2 * R0 * (1 - R0**2))

# (b) iid random wrapped-Cauchy sample (R0 = 1/2) for N = 200, several seeds
for seed in range(3):
    rng = np.random.default_rng(seed)
    xb = rng.standard_cauchy(N) * np.log(1 / R0)   # wrapped Cauchy with |<e^{ix}>| = R0
    Zb = np.exp(1j * xb).mean()
    run(xb, np.full(N, w0), f"(b) iid seed {seed}", w0 + eps * (1 + abs(Zb)**2) / 2)

# (c) heterogeneous frequencies (Cauchy, gamma = 0.01): R should decay ~ exp(-gamma t)
rng = np.random.default_rng(7)
g = 0.01
wc = w0 + g * np.tan(np.pi * ((np.arange(N) + 0.5) / N - 0.5))
ts = np.linspace(0, 100, 1001)
sol = solve_ivp(rhs, (0, 100), xa, t_eval=ts, args=(wc,), method="DOP853", rtol=1e-10, atol=1e-10)
Rc = np.abs(np.exp(1j * sol.y).mean(axis=0))
print("(c) gamma=0.01: R(0)=%.5f R(50)=%.5f R(100)=%.5f ; OA pred R(50)=%.5f R(100)=%.5f"
      % (Rc[0], Rc[500], Rc[1000], R0 * np.exp(-g * 50), R0 * np.exp(-g * 100)))
