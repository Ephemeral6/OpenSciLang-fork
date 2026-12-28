"""Independent check of the modern claims attached to Principia Cor. I.

Prop. A: position at time T equals D = b + c (b = AB, c = AC as vectors).
Prop. B: A holds and r(t) stays on the closed segment AD for all 0 <= t <= T.
Each case integrates the motion for "M alone", "N alone" and "both", builds
D from the two separate end points, and reports |r_both(T) - D| and the
maximum distance of the combined path from segment AD.
"""
import numpy as np
from scipy.integrate import solve_ivp

T = 1.0
TOL = 1e-9
ts = np.linspace(0.0, T, 2001)


def seg_dist(P, D):
    # distance of points P (n,2) from the closed segment [0, D]
    s = np.clip(P @ D / (D @ D), 0.0, 1.0)
    return np.linalg.norm(P - np.outer(s, D), axis=1)


def report(name, rb, rc, rbc):
    D = rb[-1] + rc[-1]
    endA = np.linalg.norm(rbc[-1] - D) / np.linalg.norm(D)
    off = seg_dist(rbc, D).max() / np.linalg.norm(D)
    A = endA < 1e-6
    B = A and off < 1e-6
    print(f"{name:38s} rel|r(T)-D|={endA:.3e}  rel max dist to AD={off:.3e}  A={A}  B={B}")
    return A, B


def ode(rhs, v0):
    sol = solve_ivp(lambda t, y: np.r_[y[2:], rhs(t, y[2:])], (0, T), np.r_[0, 0, v0],
                    t_eval=ts, rtol=1e-12, atol=1e-14)
    return sol.y[:2].T


# impulses M, N give initial velocities u, w (unit mass)
u = np.array([2.0, 0.0])
w = np.array([0.6, 1.0])

# 1 positive control: free motion after impulses (Law I)
free = lambda t, v: 0 * v
report("1 impulses, no resistance (control)", ode(free, u), ode(free, w), ode(free, u + w))

# 2 linear resistance a = -k v (isotropic linear kernel, common time profile)
k = 1.7
lin = lambda t, v: -k * v
report("2 linear drag k=1.7", ode(lin, u), ode(lin, w), ode(lin, u + w))

# 3 quadratic resistance a = -k |v| v
quad = lambda t, v: -k * np.linalg.norm(v) * v
report("3 quadratic drag k=1.7", ode(quad, u), ode(quad, w), ode(quad, u + w))
# closed form for straight-line quadratic drag: s(T) = ln(1 + k v0 T)/k
s = lambda v0: np.log1p(k * v0 * T) / k
Dq = s(np.linalg.norm(u)) * u / np.linalg.norm(u) + s(np.linalg.norm(w)) * w / np.linalg.norm(w)
rq = s(np.linalg.norm(u + w)) * (u + w) / np.linalg.norm(u + w)
print(f"   closed form: D={Dq}, r(T)={rq}, rel diff={np.linalg.norm(rq - Dq) / np.linalg.norm(Dq):.4f}")
# negative control: equal speeds |u|=|w| -> by symmetry A should hold even with quadratic drag?
u2, w2 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
report("3b quadratic drag, |u|=|w| (orthogonal)", ode(quad, u2), ode(quad, w2), ode(quad, u2 + w2))

# 4 mixed: M is an impulse, N is a constant force (Newton's Cor. I sketch has both as impulses)
g = np.array([0.0, 2.0])
rb = ode(free, u)
rc = ode(lambda t, v: g, np.zeros(2))
rbc = ode(lambda t, v: g, u)
report("4 impulse + constant force", rb, rc, rbc)

# 5 anisotropic linear drag a = -K v, K = diag(0.5, 4)
K = np.diag([0.5, 4.0])
an = lambda t, v: -K @ v
report("5 anisotropic linear drag", ode(an, u), ode(an, w), ode(an, u + w))

# 6 overshoot: common scalar profile h(t) with h(0)=0, h(T)=1, max h > 1
h = lambda t: np.sin(np.pi * t / (2 * T)) ** 2 + 0.8 * np.sin(np.pi * t / T)
bvec, cvec = np.array([3.0, 0.0]), np.array([1.0, 2.0])
H = h(ts)
print(f"   overshoot profile: h(T)={h(T):.12f}, max h={H.max():.4f}")
report("6 common profile with overshoot", np.outer(H, bvec), np.outer(H, cvec), np.outer(H, bvec + cvec))
# 6b same profile shape but monotone in [0,1] (control)
H2 = np.sin(np.pi * ts / (2 * T)) ** 2
report("6b common profile in [0,1] (control)", np.outer(H2, bvec), np.outer(H2, cvec), np.outer(H2, bvec + cvec))

# ---- recompute the specific parameter points quoted in legacy-7371c281723c
print("\n-- parameter points of the reviewed record (my own integration) --")
fine = np.linspace(0, T, 20001)


def ode_f(rhs, v0, tt=fine, T_=T):
    sol = solve_ivp(lambda t, y: np.r_[y[2:], rhs(t, y[2:])], (0, T_), np.r_[0, 0, v0],
                    t_eval=tt, rtol=1e-12, atol=1e-14)
    return sol.y[:2].T


def line_dist(P, D):
    return np.abs(P[:, 0] * D[1] - P[:, 1] * D[0]) / np.linalg.norm(D)


lin1 = lambda t, v: -v
quad1 = lambda t, v: -np.linalg.norm(v) * v
an13 = lambda t, v: np.array([-v[0], -3 * v[1]])
for nm, f in (("linear a=-v", lin1), ("quad a=-|v|v", quad1), ("aniso a=(-vx,-3vy)", an13)):
    B = ode_f(f, [3, 0])[-1]; C = ode_f(f, [0, 4])[-1]; P = ode_f(f, [3, 4])
    print(f"{nm:20s} B={B.round(6)} C={C.round(6)} end={P[-1].round(6)} |end-(B+C)|={np.linalg.norm(P[-1]-B-C):.6f} "
          f"max dist to line AD={line_dist(P, B + C).max():.6f}")
P = ode_f(quad1, [3, 3])
print(f"quad, v0=(3,3): end={P[-1].round(6)} ratio to ln4={P[-1][0]/np.log(4):.6f} max dist to diagonal={line_dist(P, np.array([1., 1.])).max():.2e}")
# mixed: constant force 1 east (T=2), impulse giving north speed 1
t2 = np.linspace(0, 2, 20001)
Pm = np.c_[t2 ** 2 / 2, t2]
print(f"mixed T=2: end={Pm[-1]} pos(t=1)={Pm[10000]} dist(t=1) to AD={line_dist(Pm[10000:10001], np.array([2., 2.]))[0]:.6f}")
# overshoot supplement: K(t,s)=t-s, h(s)=12-30s
import sympy as sp
t_, s_ = sp.symbols("t s")
psi = sp.expand(sp.integrate((t_ - s_) * (12 - 30 * s_), (s_, 0, t_)))
print("psi(t) =", psi, " psi(1) =", psi.subs(t_, 1), " psi(4/5) =", psi.subs(t_, sp.Rational(4, 5)),
      " argmax on [0,1]:", sp.solve(sp.diff(psi, t_), t_))
# rotated anisotropy: principal axes at 45 deg, rates 1 and 3, v0=(3,0)
Rm = np.array([[np.cos(np.pi / 4), -np.sin(np.pi / 4)], [np.sin(np.pi / 4), np.cos(np.pi / 4)]])
Kr = Rm @ np.diag([1.0, 3.0]) @ Rm.T
P = ode_f(lambda t, v: -Kr @ v, [3, 0])
print(f"rotated aniso: B={P[-1].round(6)} max dist to line AB={line_dist(P, P[-1]).max():.6f}")
