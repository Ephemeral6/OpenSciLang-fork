"""Follow-up: (1) long-window rate at eta=0.5, alpha=20 by exact Floquet propagation of (q, p)
(one-period monodromy matrix powers, angle lifted over each period by dense sampling of period 1);
(2) alpha=0.02 rate at the record's window end 628319*0.01; (3) square wave tau=1.03 with
renormalisation (the lift is unaffected by scaling (q, p))."""
import numpy as np
from scipy.integrate import solve_ivp

eta, a = 0.5, 20.0
T = 2 * np.pi / a
ts = np.linspace(0, T, 4001)
rhs = lambda t, y: [y[1], -(1 + eta * np.sin(a * t)) * y[0]]
cols = [solve_ivp(rhs, (0, T), y0, method="DOP853", rtol=1e-14, atol=1e-16, t_eval=ts).y
        for y0 in ([1.0, 0.0], [0.0, 1.0])]
Phi = np.stack([cols[0], cols[1]], axis=-1)  # shape (2, nt, 2): Phi[:, k, :] = fundamental matrix at ts[k]
M = Phi[:, -1, :]
w_s = np.sqrt(1 + eta * np.sin(a * ts))


def lift_long(psi0, tend):
    nper = int(tend // T)
    rem = tend - nper * T
    v = np.array([np.sin(psi0), np.cos(psi0)])  # q, p with omega(0)=1
    lift = psi0
    for _ in range(nper):
        traj = np.einsum("ikj,j->ik", Phi, v)
        ang = np.unwrap(np.arctan2(w_s * traj[0], traj[1]))
        lift += ang[-1] - ang[0]
        v = traj[:, -1] / np.linalg.norm(traj[:, -1])
    sol = solve_ivp(rhs, (0, rem), v, method="DOP853", rtol=1e-14, atol=1e-16,
                    t_eval=np.linspace(0, rem, 4001))
    ws = np.sqrt(1 + eta * np.sin(a * sol.t))
    ang = np.unwrap(np.arctan2(ws * sol.y[0], sol.y[1]))
    lift += ang[-1] - ang[0]
    return (lift - psi0) / tend


for psi0 in (0.3, 1.0):
    for tend in (2000.0, 20000.0):
        print(f"floquet-propagated eta=0.5 alpha=20 psi0={psi0} t={tend}: R={lift_long(psi0, tend):.10f}")


def f(t, y, eta=0.5, a=0.02):
    s, c = np.sin(a * t), np.cos(a * t)
    w = np.sqrt(1 + eta * s)
    return [w + 0.5 * eta * a * c / (2 * (1 + eta * s)) * np.sin(2 * y[0]), w]


for tend in (20 * 2 * np.pi / 0.02, 628319 * 0.01):
    s = solve_ivp(f, (0, tend), [0.3, 0.0], method="Radau", rtol=1e-12, atol=1e-13)
    psi, intw = s.y[:, -1]
    print(f"alpha=0.02 eta=0.5 t={tend:.6f}: R_psi={(psi - 0.3) / tend:.10f} R_phi={intw / tend:.10f} psi-phi={psi - 0.3 - intw:+.6f}")


def seg(w, tau):
    c, s_ = np.cos(w * tau), np.sin(w * tau)
    return np.array([[c, s_ / w], [-w * s_, c]])


tau, ncyc = 1.03, int(20000 / 1.03)
q, p, lift = np.sin(0.3), np.cos(0.3), 0.3
for _ in range(ncyc):
    for w, wn in ((1.0, 2.0), (2.0, 1.0)):
        lift += w * tau
        q, p = seg(w, tau) @ np.array([q, p])
        nrm = np.hypot(q, p); q, p = q / nrm, p / nrm
        new = np.arctan2(wn * q, p)
        lift += (new - lift + np.pi) % (2 * np.pi) - np.pi
print(f"square tau=1.03 ncyc={ncyc}: rate={(lift - 0.3) / (ncyc * 2 * tau):.6f}")
