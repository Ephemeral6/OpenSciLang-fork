"""Independent re-derivation of the side tests reported in legacy-3d926482574d.

B: omega = sqrt(1 + eta sin(alpha t)); finite-window rate R_t = (psi(t)-psi0)/t from eq (5a),
   psi - phi at window end, monodromy (Floquet) rate; eta in {0.1, 0.5}, alpha in {0.02, 20, 40}.
A: square wave omega = 1 on [0,tau), 2 on [tau,2tau); exact segment propagation of (q, p) by
   2x2 matrices; rate from the continuous lift of arg(p, omega q) and from the half-trace.
C: q'' + 2 gamma q' + w0^2 q = F0 cos(Om t), q(0)=1, q'(0)=0; zero times by event location.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad

RT, AT = 1e-12, 1e-13


def B_psi(eta, a, psi0, T):
    def f(t, y):
        s, c = np.sin(a * t), np.cos(a * t)
        w = np.sqrt(1 + eta * s)
        return [w + 0.5 * eta * a * c / (2 * (1 + eta * s)) * np.sin(2 * y[0]), w]
    sol = solve_ivp(f, (0, T), [psi0, 0.0], method="DOP853", rtol=RT, atol=AT)
    psi, intw = sol.y[:, -1]
    return (psi - psi0) / T, intw / T, psi - (psi0 + intw)


def B_mono(eta, a):
    T = 2 * np.pi / a
    M = np.zeros((2, 2))
    for j, y0 in enumerate(([1.0, 0.0], [0.0, 1.0])):
        s = solve_ivp(lambda t, y: [y[1], -(1 + eta * np.sin(a * t)) * y[0]], (0, T), y0,
                      method="DOP853", rtol=1e-13, atol=1e-14)
        M[:, j] = s.y[:, -1]
    mu = np.trace(M) / 2
    # fast inputs: one modulation period turns the phase by less than pi (principal branch)
    return np.arccos(mu) / T, mu, np.linalg.det(M)


def mean_w(eta):
    return quad(lambda th: np.sqrt(1 + eta * np.sin(th)), 0, 2 * np.pi, epsrel=1e-13)[0] / (2 * np.pi)


def seg(w, tau):
    c, s = np.cos(w * tau), np.sin(w * tau)
    return np.array([[c, s / w], [-w * s, c]])


def A_square(tau, ncyc, psi0=0.3, w1=1.0, w2=2.0):
    # start at t=0 in the w1 segment with psi = psi0 (I arbitrary)
    q, p = np.sin(psi0) / w1, np.cos(psi0)
    lift = psi0
    for _ in range(ncyc):
        for w in (w1, w2):
            # within a constant-w segment psi advances exactly by w*tau
            lift += w * tau
            q, p = seg(w, tau) @ np.array([q, p])
            wn = w2 if w == w1 else w1
            new = np.arctan2(wn * q, p)
            lift += (new - lift + np.pi) % (2 * np.pi) - np.pi
    return (lift - psi0) / (ncyc * 2 * tau)


def A_floq(tau, w1=1.0, w2=2.0):
    M = seg(w2, tau) @ seg(w1, tau)
    mu = np.trace(M) / 2
    return mu, (np.arccos(mu) / (2 * tau) if abs(mu) < 1 else float("nan"))


def C_zeros(F0, Om=1.3, gamma=0.5, w0=1.0, T=40.0):
    def f(t, y):
        return [y[1], -2 * gamma * y[1] - w0 ** 2 * y[0] + F0 * np.cos(Om * t)]
    ev = lambda t, y: y[0]
    s = solve_ivp(f, (0, T), [1.0, 0.0], method="DOP853", rtol=RT, atol=AT, events=ev)
    z = s.t_events[0]
    return z, np.diff(z)


if __name__ == "__main__":
    print("== B ==")
    for eta in (0.1, 0.5):
        mw = mean_w(eta)
        print(f"eta={eta}: <omega>={mw:.10f}")
        for a, T in ((0.02, 20 * 2 * np.pi / 0.02), (20.0, 2000.0)):
            R, Rphi, d = B_psi(eta, a, 0.3, T)
            print(f"  alpha={a} T={T:.4f} psi0=0.3: R_psi={R:.10f} R_phi={Rphi:.10f} psi-phi={d:+.6f}")
        for a in (20.0, 40.0):
            r, mu, det = B_mono(eta, a)
            print(f"  alpha={a} monodromy: mu={mu:.11f} rate={r:.10f} det={det:.12f}"
                  f"  1+eta^2/(4 alpha^2)={1 + eta ** 2 / (4 * a * a):.8f}")
    for psi0 in (0.3, 1.0):
        for T in (2000.0, 20000.0):
            R, _, d = B_psi(0.5, 20.0, psi0, T)
            print(f"  eta=0.5 alpha=20 psi0={psi0} T={T}: R_psi={R:.10f} psi-phi={d:+.6f}")

    print("== A (square wave w1=1, w2=2) ==")
    print(f"<w>=1.5 sqrt<w^2>={np.sqrt(2.5):.6f}  max jump atan((k-1)/(2 sqrt k)), k=2: {np.arctan(1 / (2 * np.sqrt(2))):.6f}")
    for tau in (100.3, 10.3, 1.03, 0.103, 0.0103, 0.00103):
        ncyc = min(max(2000, int(20000 / tau)), 2000000)
        mu, fr = A_floq(tau)
        r = A_square(tau, ncyc)
        print(f"  tau={tau}: |mu|={abs(mu):.4f} rate(t={ncyc * 2 * tau:.1f})={r:.6f} floquet(principal)={fr:.7f}")

    print("== C (gamma=0.5, w0=1, Om=1.3) ==")
    for F0 in (0.0, 1e-3):
        z, dz = C_zeros(F0)
        print(f"  F0={F0}: zeros={np.round(z, 3).tolist()}")
        print(f"          spacings={np.round(dz, 4).tolist()}")
    print(f"  pi/sqrt(w0^2-gamma^2)={np.pi / np.sqrt(0.75):.4f}  pi/Om={np.pi / 1.3:.4f}")
