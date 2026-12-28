"""Compare items of record legacy-2d3bcc4930e8 with an independent computation (SI units).
Model: m x'' + c x' + k x = +F_c on the initial branch v<0 (x(0)=x0>0, v(0)=0, F_c<k x0, a<w0).
Averaged envelope (Axioms 14(8):554, Eq. 20 in dimensional form): A' = -a A - b,
a = c/(2m), b = 2 F_c/(pi m w0).
"""
import math
import mpmath as mp
from scipy.integrate import solve_ivp

mp.mp.dps = 40


def first_stop(m, k, c, Fc, x0):
    m, k, c, Fc, x0 = map(mp.mpf, (m, k, c, Fc, x0))
    w0 = mp.sqrt(k / m); a = c / (2 * m); wd = mp.sqrt(w0**2 - a**2)
    t1 = mp.pi / wd; xc = Fc / k
    return t1, xc - (x0 - xc) * mp.exp(-a * t1)


def env_closed(m, k, c, Fc, x0, t):
    m, k, c, Fc, x0, t = map(mp.mpf, (m, k, c, Fc, x0, t))
    w0 = mp.sqrt(k / m); a = c / (2 * m); b = 2 * Fc / (mp.pi * m * w0)
    if a == 0:
        return x0 - b * t
    return (x0 + b / a) * mp.exp(-a * t) - b / a


def env_ode(m, k, c, Fc, x0, t):
    w0 = math.sqrt(k / m); a = c / (2 * m); b = 2 * Fc / (math.pi * m * w0)
    s = solve_ivp(lambda tt, y: [-a * y[0] - b], [0, t], [x0], method="DOP853", rtol=1e-13, atol=1e-15)
    return s.y[0][-1]


def ode_first_stop(m, k, c, Fc, x0):
    f = lambda t, y: [y[1], (-k * y[0] - c * y[1] + Fc) / m]
    ev = lambda t, y: y[1]
    ev.terminal, ev.direction = True, 1
    s = solve_ivp(f, [0, 100], [x0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15, events=ev)
    return s.t_events[0][0], s.y_events[0][0][0]


print("== Counterexample m=k=x0=1, c=0.1, Fc=0.005 ==")
t1, x1 = first_stop(1, 1, 0.1, 0.005, 1)
print("t1 =", mp.nstr(t1, 15), " x1 =", mp.nstr(x1, 15))
print("ODE  t1, x1 =", ode_first_stop(1, 1, 0.1, 0.005, 1))
e = env_closed(1, 1, 0.1, 0.005, 1, t1)
print("A(t1) closed =", mp.nstr(e, 15), " A(t1) via ODE of A' =", env_ode(1, 1, 0.1, 0.005, 1, float(t1)))
print("A(t1) - |x1| =", mp.nstr(e - abs(x1), 6), " relative % =", mp.nstr(100 * (e - abs(x1)) / abs(x1), 6))

print("\n== Stable forms vs closed form (m=k=x0=1, Fc=0.005) ==")
for c in [0.1, 1e-3, 1e-8]:
    a = c / 2; b = 2 * 0.005 / math.pi
    for t in [1.0, 3.0]:
        stable = math.exp(-a * t) + b * t * (math.expm1(-a * t) / (a * t))
        print(c, t, repr(stable), mp.nstr(env_closed(1, 1, c, 0.005, 1, t), 17))
    tavg_rec = (1 / b) * math.log1p(a / b) / (a / b)
    tavg_mp = mp.log(1 + mp.mpf(a) / mp.mpf(b)) / mp.mpf(a)
    print("  t_avg record form", repr(tavg_rec), " (1/a)ln(1+a x0/b) =", mp.nstr(tavg_mp, 17),
          " A(t_avg) =", mp.nstr(env_closed(1, 1, c, 0.005, 1, tavg_mp), 5))
    s = 1.0  # evaluate at t = t_avg - s
    near = b * s * (math.expm1(a * s) / (a * s))
    print("  near-zero form at t=t_avg-1:", repr(near), mp.nstr(env_closed(1, 1, c, 0.005, 1, tavg_mp - 1), 17))

print("\n== Control: lambda=0.4 fixed (m=k=x0=1 -> c=0.4), mu=Fc from 0 to 0.03 ==")
for Fc in [0.0, 0.01, 0.02, 0.03]:
    t1, x1 = first_stop(1, 1, 0.4, Fc, 1)
    e = env_closed(1, 1, 0.4, Fc, 1, t1)
    print(Fc, mp.nstr(t1, 13), mp.nstr(x1, 13), mp.nstr(e, 13), mp.nstr(e - abs(x1), 6))

print("\n== Dimensionless cross-check r''=-r+mu-lam r' (lam=0.1, mu=0.005) vs same SI case ==")
lam, mu = mp.mpf("0.1"), mp.mpf("0.005"); eps = mp.sqrt(1 - lam**2 / 4)
print("r1 =", mp.nstr(mu - (1 - mu) * mp.exp(-lam * mp.pi / (2 * eps)), 15))

print("\n== Pure Coulomb, mu=1/50: average zero tau = pi/(2 mu) ==")
mu = mp.mpf(1) / 50
print("tau_avg/pi =", mp.pi / (2 * mu) / mp.pi, " exact half-cycle decrement 2mu -> zero after", 1 / (2 * mu), "half cycles")
print("integer pair (q, 2p) for p=1,q=50:", (50, 2), " 20p<=q for p=1,q=19:", 20 * 1 <= 19)
