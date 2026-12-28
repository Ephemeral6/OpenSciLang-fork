"""Independent check of psi - phi for q'' = -omega(t)^2 q, omega = sqrt(1 + 0.5 sin(alpha t)).

Definitions follow Fiore, J. Phys. A 58 (2025) 055202 (arXiv:2205.01781v2):
  eq (4)  psi = arg(p, omega q)            (unwrapped, continuous)
  eq (5a) psi' = omega + omega'/(2 omega) sin(2 psi)
  eq (30) phi(t) = psi* + int_{t*}^t omega dz,  t* = 0, psi* = psi0.
Two independent routes for psi: (A) integrate (5a) directly; (B) integrate q, p and unwrap
atan2(omega q, p). Floquet rate from the one-period monodromy matrix (rotation number via lift).
"""
import numpy as np
from scipy.integrate import solve_ivp, quad

EPS = 0.5
RT, AT = 1e-12, 1e-13


def om(t, a):
    return np.sqrt(1 + EPS * np.sin(a * t))


def domega_over_omega(t, a):
    return EPS * a * np.cos(a * t) / (2 * (1 + EPS * np.sin(a * t)))


def rhs_psi(t, y, a):
    w = om(t, a)
    return [w + 0.5 * domega_over_omega(t, a) * np.sin(2 * y[0]), w]  # [psi, int omega]


def rhs_qp(t, y, a):
    q, p, ang_prev = y  # third component unused placeholder
    return [p, -(1 + EPS * np.sin(a * t)) * q, 0.0]


def route_A(a, psi0, T, method="DOP853"):
    s = solve_ivp(rhs_psi, (0, T), [psi0, 0.0], args=(a,), method=method, rtol=RT, atol=AT)
    psi, intw = s.y[0, -1], s.y[1, -1]
    return psi, psi0 + intw


def route_B(a, psi0, T, nsamp_per_unit=50):
    # initial point with I = 1/2 arbitrary: p = cos psi0 * sqrt(omega), omega q = sin psi0 * sqrt(omega)
    w0 = om(0.0, a)
    q0 = np.sin(psi0) / np.sqrt(w0)
    p0 = np.cos(psi0) * np.sqrt(w0)
    ts = np.linspace(0, T, int(T * max(nsamp_per_unit, 5 * a)) + 1)
    s = solve_ivp(rhs_qp, (0, T), [q0, p0, 0.0], args=(a,), method="DOP853",
                  rtol=RT, atol=AT, t_eval=ts)
    ang = np.unwrap(np.arctan2(om(s.t, a) * s.y[0], s.y[1]))
    ang += psi0 - ang[0]
    intw = quad(om, 0, T, args=(a,), limit=20000)[0] if a * T < 2e4 else None
    return ang[-1], intw


def mean_omega():
    return quad(lambda th: np.sqrt(1 + EPS * np.sin(th)), 0, 2 * np.pi, epsabs=1e-15, epsrel=1e-14)[0] / (2 * np.pi)


def floquet_rate(a, psi0=0.3):
    T = 2 * np.pi / a
    # rotation number: average psi advance per period over many periods
    N = 200
    psiN, _ = route_A(a, psi0, N * T)
    rate_lift = (psiN - psi0) / (N * T)
    # monodromy matrix eigenphase
    M = np.zeros((2, 2))
    for j, y0 in enumerate(([1.0, 0.0, 0.0], [0.0, 1.0, 0.0])):
        s = solve_ivp(rhs_qp, (0, T), y0, args=(a,), method="DOP853", rtol=1e-13, atol=1e-14)
        M[:, j] = s.y[:2, -1]
    tr = np.trace(M)
    theta = np.arccos(np.clip(tr / 2, -1, 1)) if abs(tr) <= 2 else float("nan")
    # choose branch theta + 2 pi k (or 2 pi k - theta) closest to the lift estimate
    cands = [(s_ * theta + 2 * np.pi * k) / T for k in range(-5, 50) for s_ in (1, -1)]
    best = min(cands, key=lambda r: abs(r - rate_lift))
    return rate_lift, best, tr


if __name__ == "__main__":
    mw = mean_omega()
    print("mean omega over a modulation period  =", repr(mw))
    print("sqrt(mean omega^2) = 1 exactly (mean of 1+0.5 sin = 1)")

    for a in (20.0,):
        rl, rf, tr = floquet_rate(a)
        print(f"alpha={a}: trace(M)={tr:.12f}  rate(lift,200 periods)={rl:.10f}  rate(monodromy)={rf:.10f}")
        print(f"   (rate - <omega>)*2000 = {(rf - mw) * 2000:.6f}")

    psi0, T = 0.3, 2000.0
    for a in (20.0, 0.02, 0.0):
        psiA, phiA = route_A(a, psi0, T)
        psiA2, phiA2 = route_A(a, psi0, T, method="Radau")
        psiB, intw = route_B(a, psi0, T)
        print(f"alpha={a}: psi(2000)={psiA:.8f} phi(2000)={phiA:.8f}  psi-phi (A,DOP853)={psiA - phiA:.8f}"
              f"  (A,Radau)={psiA2 - phiA2:.8f}  (B,q-p unwrap)={psiB - phiA:.8f}")
        if intw is not None:
            print(f"   check int omega by quad: {intw:.10f} vs ODE {phiA - psi0:.10f}")
        print(f"   finite-window rate psi: (psi(2000)-psi0)/2000 = {(psiA - psi0) / T:.10f};"
              f" phi rate = {(phiA - psi0) / T:.10f}")

    # finite-window rates at alpha = 0.02 for other windows / initial phases
    a = 0.02
    for T2 in (2 * np.pi / a, 1000.0, 2000.0, 4 * np.pi / a):
        for p0 in (0.0, 0.3, 1.0):
            psiA, phiA = route_A(a, p0, T2)
            print(f"alpha=0.02 T={T2:.4f} psi0={p0}: (psi-psi0)/T={(psiA - p0) / T2:.10f}  psi-phi={psiA - phiA:+.6e}")

    # sensitivity at alpha=20 to psi0 and end time
    a = 20.0
    for p0 in (0.0, 0.3, 1.0):
        for T2 in (1990.0, 2000.0, 2010.0):
            psiA, phiA = route_A(a, p0, T2)
            print(f"alpha=20 psi0={p0} T={T2}: psi-phi={psiA - phiA:.6f}")
