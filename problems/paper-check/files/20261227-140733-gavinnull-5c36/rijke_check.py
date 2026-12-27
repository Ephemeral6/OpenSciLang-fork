"""Independent check of the n=0 fundamental frequency of the Rijke tube in
Liang et al., Aerospace 2022, 9(10), 593, Sec. 2.2 / 4.1.
Inputs from Sec. 2.2: L = 3 m, open-open (p' = 0), flame at L/4, flame width
0.02 m, T1 = 300 K, T2 = 700 K, gamma = 1.4, air.
Method A: jump in T at x_f, analytic dispersion relation (brentq).
Method B: 1-D Helmholtz  d/dx(T dp/dx) + w^2/(gamma R) p = 0 with a linear
T ramp of width w_f centred at x_f, solved with scipy solve_ivp + brentq.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

g = 1.4
L = 3.0


def f_jump(T1, T2, xf, R=287.05, L=L):
    c1, c2 = np.sqrt(g * R * T1), np.sqrt(g * R * T2)
    a, b = xf, L - xf

    def D(f):
        w = 2 * np.pi * f
        k1, k2 = w / c1, w / c2
        # p = A sin(k1 x) | B sin(k2 (L-x)); continuity of p and u (rho c = g p / c)
        return c1 * np.cos(k1 * a) * np.sin(k2 * b) + c2 * np.sin(k1 * a) * np.cos(k2 * b)

    fs = np.linspace(1, 200, 20000)
    v = D(fs)
    i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0][0]
    return brentq(D, fs[i], fs[i + 1], xtol=1e-12)


def f_ramp(T1, T2, xf, wf, R=287.05, L=L, closed_inlet=False, nth=1, fmax=120):
    x1, x2 = xf - wf / 2, xf + wf / 2

    def T(x):
        if wf == 0:
            return T1 if x < xf else T2
        return T1 + (T2 - T1) * np.clip((x - x1) / wf, 0, 1)

    def end_p(f):
        w = 2 * np.pi * f
        # y = [p, T dp/dx]
        rhs = lambda x, y: [y[1] / T(x), -w**2 / (g * R) * y[0]]
        y0 = [1.0, 0.0] if closed_inlet else [0.0, 1.0]
        s = solve_ivp(rhs, [0, L], y0, rtol=1e-11, atol=1e-13, max_step=wf / 20 if wf else 0.01)
        return s.y[0, -1]

    fs = np.arange(20, fmax, 2.0)
    v = [end_p(f) for f in fs]
    roots = []
    for i in range(len(fs) - 1):
        if np.sign(v[i]) != np.sign(v[i + 1]):
            roots.append(brentq(end_p, fs[i], fs[i + 1], xtol=1e-9))
            if len(roots) == nth:
                return roots[-1]


if __name__ == "__main__":
    print("positive control, uniform 300 K: analytic c/2L =", np.sqrt(g * 287.05 * 300) / (2 * L))
    print("  jump code T1=T2=300  :", f_jump(300, 300, 0.75))
    print("  ramp code T1=T2=300  :", f_ramp(300, 300, 0.75, 0.02))
    print("Paper setup (cold upstream quarter, hot 3/4):")
    print("  jump  xf=0.75        :", f_jump(300, 700, 0.75))
    print("  ramp  centred 0.75   :", f_ramp(300, 700, 0.75, 0.02))
    print("  ramp  0.74-0.76 vs 0.75-0.77 (block start at 0.75):", f_ramp(300, 700, 0.76, 0.02))
    for R in (287.0, 287.05, 288.0):
        print(f"  jump R={R}         :", f_jump(300, 700, 0.75, R=R))
    print("Alternative readings:")
    print("  hot quarter (flame at 3L/4 from cold inlet):", f_jump(300, 700, 2.25))
    print("  uniform 700 K c/2L                         :", np.sqrt(g * 287.05 * 700) / (2 * L))
    for xf in (0.70, 0.80):
        print(f"  jump xf={xf}       :", f_jump(300, 700, xf))
    print("  ramp, closed inlet (dp/dx=0 at x=0)        :", f_ramp(300, 700, 0.75, 0.02, closed_inlet=True))
    print("  ramp, L = 2.8 m, xf = 0.7                  :", f_ramp(300, 700, 0.7, 0.02, L=2.8))
    print("Higher modes, paper setup (ramp): 2nd, 3rd   :",
          f_ramp(300, 700, 0.75, 0.02, nth=2, fmax=300), f_ramp(300, 700, 0.75, 0.02, nth=3, fmax=300))
    # dimensional check of the mean heat release expression in Sec. 4.1 (p1 = 101325 Pa assumed)
    A = np.pi * 0.1**2
    flux = g / (g - 1) * 101325 * (700 / 300 - 1) * 1.0   # = rho1 u1 cp (T2-T1), W/m^2
    print("Qbar as printed [W/m^2]:", flux, " x A [W]:", flux * A,
          " q = flux*A/(A*0.02) [W/m^3]:", flux * A / (A * 0.02), " 1/A:", 1 / A)
