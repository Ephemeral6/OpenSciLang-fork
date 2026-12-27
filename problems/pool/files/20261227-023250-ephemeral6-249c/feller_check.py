"""Independent re-check of legacy-3d665f36b6ef (Dutykh 2019, Mathematics 7, 1067, Sec. 3.1, Remark 3).

Written from scratch; does not run the original record's code.
Exact parts use sympy / fractions; section 5 is a float experiment (labelled).
"""
from fractions import Fraction as F
import math
import sympy as sp
import numpy as np


# ------------------------------------------------------------------ the printed explicit update
def step(X, P, h, sign=+1, w_update=None):
    """Y_k^{n+1} = Y_k - h Y_k/dP_k {dP_{k+1/2}/(Y_{k+1}-Y_k) - dP_{k-1/2}/(Y_k-Y_{k-1})}, k=1..N-1;
    Remark 3 right end: Y_N^{n+1} = Y_N + h Y_N/dP_N * dP_{N-1/2}/(Y_N-Y_{N-1}), dP_N=(P_N-P_{N-2})/2.
    X_0 = 0 kept fixed. h = eta*dt*exp(gamma t^n). `sign=-1` flips the brace (negative control)."""
    N = len(X) - 1
    w = weights(P) if w_update is None else w_update
    Y = list(X)
    for k in range(1, N):
        br = (P[k + 1] - P[k]) / (X[k + 1] - X[k]) - (P[k] - P[k - 1]) / (X[k] - X[k - 1])
        Y[k] = X[k] - sign * h * X[k] / w[k] * br
    Y[N] = X[N] + sign * h * X[N] / w[N] * (P[N] - P[N - 1]) / (X[N] - X[N - 1])
    return Y


def weights(P):
    N = len(P) - 1
    w = [None] + [((P[k + 1] - P[k]) + (P[k] - P[k - 1])) / 2 for k in range(1, N)]
    w.append((P[N] - P[N - 2]) / 2)
    return w


def S(X, w):
    return sum(w[k] * X[k] for k in range(1, len(X)))


# ------------------------------------------------------------------ 1. symbolic identity for N = 2..6
h = sp.symbols("h", positive=True)
for N in range(2, 7):
    Xs = [sp.Integer(0)] + list(sp.symbols(f"x1:{N+1}", positive=True))
    Ps = list(sp.symbols(f"p0:{N+1}"))
    w = weights(Ps)
    Y = step(Xs, Ps, h)
    diff = sp.simplify(S(Y, w) - S(Xs, w) - h * (Ps[N] - Ps[0]))
    assert diff == 0, N
    # N1 negative control: flipped sign gives -h(P_N - P_0)
    Yf = step(Xs, Ps, h, sign=-1)
    assert sp.simplify(S(Yf, w) - S(Xs, w) + h * (Ps[N] - Ps[0])) == 0
print("1. S' - S = h (P_N - P_0) holds symbolically for N = 2..6 (and flips sign under N1)")

# N2: geometric-mean weights in the update, arithmetic weights in the sum
X = [F(0), F(1), F(2), F(3)]
P = [F(i, 7) for i in (0, 1, 6, 7)]
wa = weights(P)
wg = [None] + [math.sqrt((P[k + 1] - P[k]) * (P[k] - P[k - 1])) for k in (1, 2)] + [float(wa[3])]
Yg = step([float(v) for v in X], [float(v) for v in P], 0.5, w_update=wg)
dS_g = sum(float(wa[k]) * Yg[k] for k in (1, 2, 3)) - float(S(X, wa))
print("N2. geometric weights in update, arithmetic in sum: dS =", dS_g, "(identity would give 0.5)")
assert abs(dS_g - 0.5) > 1e-3

# ------------------------------------------------------------------ 2. the 4-node example
w = weights(P)
assert w[1:] == [F(3, 7)] * 3 and S(X, w) == F(18, 7)
hh = sp.symbols("hh")
Ysym = step([sp.Integer(v) for v in (0, 1, 2, 3)], [sp.Rational(i, 7) for i in (0, 1, 6, 7)], hh)
disp = [sp.simplify((Ysym[k] - k) / hh) for k in (1, 2, 3)]
gaps = [sp.expand(Ysym[k] - Ysym[k - 1]) for k in (1, 2, 3)]
print("2. displacements / h:", disp, " new gaps:", gaps)
assert disp == [sp.Rational(-4, 3), sp.Rational(8, 3), 1]
assert gaps == [1 - sp.Rational(4, 3) * hh, 1 + 4 * hh, 1 - sp.Rational(5, 3) * hh]
# order preserved iff all gaps > 0 for h > 0: first zero is at h = 3/5
zeros = sorted(r for g in gaps for r in sp.solve(g, hh) if r > 0)
print("   positive roots of the gaps:", zeros)
assert zeros[0] == sp.Rational(3, 5)
for j in range(1, 8):
    hj = F(j, 10)
    Y = step(X, P, hj)
    g = [Y[k] - Y[k - 1] for k in (1, 2, 3)]
    assert S(Y, w) - S(X, w) == hj
    tag = "ok" if min(g) > 0 else ("collision" if min(g) == 0 else "crossing")
    rho = [(P[k] - P[k - 1]) / g[k - 1] for k in (1, 2, 3)] if tag == "ok" else None
    print(f"   h={hj}: 30*Y={[30*v for v in Y]}, S={S(Y, w)}, {tag}",
          f"min density={min(rho)}, integral={sum(r*gg for r, gg in zip(rho, g))}" if rho else "")
    if j == 5:
        assert [30 * v for v in Y] == [0, 10, 100, 105] and min(rho) == F(5, 21) and S(Y, w) == F(43, 14)
    if j == 7:
        assert g[2] < 0 and min(Y) >= 0
# N4
Ya = step(X, P, F(3, 5) - F(1, 1000))
Yb = step(X, P, F(3, 5))
assert Ya[3] - Ya[2] > 0 and Yb[3] - Yb[2] == 0
print("N4. h = 3/5 - 1/1000: last gap", Ya[3] - Ya[2], "; h = 3/5: last gap", Yb[3] - Yb[2])

# ------------------------------------------------------------------ 3. continuum first-moment law of Eq. (1)
x = sp.symbols("x", positive=True)
g_, e_ = sp.symbols("gamma eta", positive=True)
a, b = sp.Rational(3, 2), sp.Integer(2)
p = x**a * sp.exp(-b * x)          # smooth test density (unnormalised), decays at infinity
flux_eq1 = -x * (g_ * p + e_ * sp.diff(p, x))                # Eq. (1): p_t = -F_x
dM_eq1 = sp.simplify(sp.integrate(x * (-sp.diff(flux_eq1, x)), (x, 0, sp.oo)))
mass = sp.integrate(p, (x, 0, sp.oo))
M = sp.integrate(x * p, (x, 0, sp.oo))
assert sp.simplify(dM_eq1 - (e_ * mass - g_ * M)) == 0
print("3. Eq. (1): dM/dt = eta*mass - gamma*M  (checked on p = x^(3/2) e^(-2x))")
# N3: Fokker-Planck of the page-2 SDE dX = -gamma X dt + sqrt(2 eta X) dW
fp_sde = sp.diff(g_ * x * p, x) + sp.diff(e_ * x * p, x, 2)
dM_sde = sp.simplify(sp.integrate(x * fp_sde, (x, 0, sp.oo)))
assert sp.simplify(dM_sde + g_ * M) == 0
print("N3. page-2 SDE Fokker-Planck: dM/dt = -gamma*M (conserved at gamma = 0)")
# Eq. (1) equals the SDE FP plus an extra drift term -(eta p)_x:
assert sp.simplify(-sp.diff(flux_eq1, x) - fp_sde + sp.diff(e_ * p, x)) == 0
print("   Eq. (1) = SDE Fokker-Planck - d/dx(eta p): Eq. (1) is the CIR law with drift eta - gamma x")
# Lagrangian form, Eq. (8): Y_t = -Y [eta e^{gt} / Y_P]_P  =>  d/dt int Y dP = eta e^{gt} (P_N - P_0)
#   (integrate by parts; Y(P_0)=0, 1/Y_P -> 0 at P_N). The discrete increment h (P_N - P_0) is its forward-Euler step.

# ------------------------------------------------------------------ 4. float experiment: stationary density, gamma = eta = 1
def run(gamma, eta, N, dt, T):
    Pn = np.linspace(0.0, 1.0 - 1e-5, N + 1)
    X0 = -np.log1p(-Pn)               # quantiles of p = exp(-x), stationary for Eq. (1) when gamma = eta
    w = np.empty(N + 1); w[0] = np.nan
    w[1:N] = (Pn[2:] - Pn[:-2]) / 2; w[N] = (Pn[N] - Pn[N - 2]) / 2
    Y = X0.copy(); t = 0.0; nsteps = int(round(T / dt))
    for n in range(nsteps):
        hn = eta * dt * math.exp(gamma * t)
        q = np.diff(Pn) / np.diff(Y)            # q_1..q_N
        qn = np.append(q, 0.0)                   # q_{N+1} = 0
        Ynew = Y.copy()
        Ynew[1:] = Y[1:] + hn * Y[1:] * (qn[:-1] - qn[1:]) / w[1:]
        Y = Ynew; t += dt
        assert np.all(np.diff(Y) > 0), "order lost"
    Xt = Y * math.exp(-gamma * t)
    return Pn, X0, Xt, w, t


Pn, X0, Xt, w4, t = run(1.0, 1.0, 100, 2e-5, 0.2)
SX0, SXt = np.nansum(w4[1:] * X0[1:]), np.nansum(w4[1:] * Xt[1:])
mid = slice(10, 90)
print(f"4. (float) gamma=eta=1, N=100, dt=2e-5, t={t:.3f}: max |X(t)-X(0)| on k=10..90 =",
      f"{np.max(np.abs(Xt[mid]-X0[mid])):.3e}; S_X(0)={SX0:.6f}, S_X(t)={SXt:.6f}")
dP = Pn[-1] - Pn[0]
pred = dP + (SX0 - dP) * math.exp(-t)     # dM/dt = eta*dP - gamma*M with gamma = eta = 1
print(f"   moment law prediction dP + (S_X(0)-dP) e^(-t) = {pred:.6f}; Remark 3 would keep {SX0:.6f}")
assert abs(SXt - pred) < 1e-5
Pn, X0, Xt, w4, t = run(0.0, 1.0, 100, 2e-5, 0.2)
SX0, SXt = np.nansum(w4[1:] * X0[1:]), np.nansum(w4[1:] * Xt[1:])
print(f"   (float) gamma=0, eta=1, same grid: S(t)-S(0) = {SXt-SX0:.8f}; eta*t*(P_N-P_0) = {0.2*(Pn[-1]-Pn[0]):.8f}")
assert abs((SXt - SX0) - 0.2 * (Pn[-1] - Pn[0])) < 1e-9
print("ALL CHECKS PASSED")
