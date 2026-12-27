"""Independent recomputation of Table 1 of Cai, AIMS Math 11(12):40300-40328 (2026).
System (2.1): x'=y, y'=z, z'=-k x-(k+mu) y-(1+mu) z+c cos x, (k,c)=(1.8,-7).
Usage: python check_table1.py [--nosim]"""
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

k, c = 1.8, -7.0
TAB = [  # (Eq, mu, Apred, Anum, Tpred, Tnum) as printed in Table 1 (p. 40312)
    (1, 1.5291474, 0.221758, 0.221757, 3.443646, 3.443645),
    (1, 1.5261474, 0.350630, 0.350625, 3.445258, 3.445261),
    (1, 1.5211474, 0.495866, 0.495854, 3.447949, 3.447959),
    (3, 0.7851032, 0.150868, 0.150719, 3.908296, 3.908297),
    (3, 0.7800000, 0.247951, 0.247319, 3.912869, 3.912883),
]

# 1. equilibria: k x - c cos x = 0
F = lambda x: k * x - c * np.cos(x)
grid = np.linspace(-6, 6, 120001)
v = F(grid)
eqs = [brentq(F, grid[i], grid[i + 1], xtol=1e-15) for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]]
print("equilibria:", ["%.10f" % e for e in eqs])

def jac(xn, mu):
    return np.array([[0, 1, 0], [0, 0, 1], [-(k + c * np.sin(xn)), -(k + mu), -(1 + mu)]])

info = {}
for n, xn in enumerate(eqs, start=1):
    dn = k + c * np.sin(xn)
    sn = c * np.sin(xn)
    print(f"E{n}: d={dn:.6f} s={sn:.6f}")
    if dn <= 0 or sn <= 0:
        continue
    # Hopf point numerically: max real part of eigenvalues of complex pair = 0
    def re_pair(mu):
        ev = np.linalg.eigvals(jac(xn, mu))
        return max(ev[np.abs(ev.imag) > 1e-9].real)
    mu_h = brentq(re_pair, 1e-6, 5, xtol=1e-15)
    mu_f = (-(k + 1) + np.sqrt((k + 1) ** 2 + 4 * sn)) / 2
    a, w = 1 + mu_h, np.sqrt(k + mu_h)
    B2, B3 = -c * np.cos(xn), c * np.sin(xn)
    # --- own Lindstedt solve of (3.38): kappa(-w^2+i w) + i nu P'(i w) = B2 (u0 + H2/2) + B3/8
    P = lambda s: (s + a) * (s * s + w * w)
    Pp = lambda s: 3 * s * s + 2 * a * s + w * w
    u0 = B2 / (4 * a * w * w)
    H2 = B2 / (4 * P(2j * w))
    rhs = B2 * (u0 + H2 / 2) + B3 / 8
    cA, cB = (-w * w + 1j * w), 1j * Pp(1j * w)
    M = np.array([[cA.real, cB.real], [cA.imag, cB.imag]])
    kappa, nu = np.linalg.solve(M, [rhs.real, rhs.imag])
    T2_own = -nu / w
    # --- paper closed forms (3.27)-(3.31), (3.9)
    N = B2**2 * (a*a + 8*w*w) + a * B3 * w*w * (a*a + 4*w*w)
    Rec1 = -N / (16 * a * w*w * (a*a + w*w) * (a*a + 4*w*w))
    Imc1 = -(B2**2 * (5*a*a + 26*w*w) + 3 * a * B3 * w*w * (a*a + 4*w*w)) / (48 * w**3 * (a*a + w*w) * (a*a + 4*w*w))
    mu2_p = -N / (8 * a * w*w * (a + w*w) * (a*a + 4*w*w))
    wp = -mu_h * w / (2 * (a*a + w*w))
    T2_p = -(Imc1 + mu2_p * wp) / w
    l1_p = 4 * Rec1 / (w * (1 + w*w + w**4))
    # --- Kuznetsov invariant l1 (Elements, eq. 3.20) from multilinear forms, <p,q>=1
    A = jac(xn, mu_h)
    q = np.array([1, 1j * w, -w * w]); q = q / np.linalg.norm(q)
    evl, evc = np.linalg.eig(A.T)
    p = evc[:, np.argmin(np.abs(evl + 1j * w))]   # A^T p = -i w p
    p = p / np.conj(np.vdot(p, q))                # <p,q> = conj(p).q = 1
    Bf = lambda u, v: np.array([0, 0, B2 * u[0] * v[0]])          # f'' = -c cos(xn) = B2
    Cf = lambda u, v, s: np.array([0, 0, B3 * u[0] * v[0] * s[0]])  # f''' = c sin(xn) = B3
    I3 = np.eye(3)
    t1 = np.vdot(p, Cf(q, q, np.conj(q)))
    t2 = -2 * np.vdot(p, Bf(q, np.linalg.solve(A, Bf(q, np.conj(q)))))
    t3 = np.vdot(p, Bf(np.conj(q), np.linalg.solve(2j * w * I3 - A, Bf(q, q))))
    l1_K = (t1 + t2 + t3).real / (2 * w)
    info[n] = dict(xn=xn, mu_h=mu_h, w=w, kappa=kappa, T2=T2_own)
    print(f"  mu_Hopf numeric={mu_h:.10f}  (2.26)={mu_f:.10f}  omega={w:.10f}")
    print(f"  own Lindstedt: mu2={kappa:.10e} T2={T2_own:.10e}")
    print(f"  paper formulas: mu2={mu2_p:.10e} T2={T2_p:.10e}  l1(3.32)={l1_p:.8f}  l1 Kuznetsov={l1_K:.8f}")

def sim(xn, mu, eps, t_tr, t_win):
    rhs = lambda t, u: [u[1], u[2], -k*u[0] - (k+mu)*u[1] - (1+mu)*u[2] + c*np.cos(u[0])]
    ev = lambda t, u: u[1]
    s = solve_ivp(rhs, (0, t_tr + t_win), [xn + eps, 0, 0], method="DOP853", rtol=1e-10, atol=1e-12,
                  max_step=0.2, events=ev, dense_output=False)
    te, ye = s.t_events[0], s.y_events[0][:, 0]
    m = te > t_tr
    te, ye = te[m], ye[m]
    zmax = s.y_events[0][m, 2] < 0
    tmax = te[zmax]
    # drift: change of peak-to-peak amplitude between first and second half of the window
    h = t_tr + t_win / 2
    A_h = [ye[zmax & (te < h)].max() - ye[~zmax & (te < h)].min(), ye[zmax & (te >= h)].max() - ye[~zmax & (te >= h)].min()]
    return ye[zmax].max() - ye[~zmax].min(), np.mean(np.diff(tmax)), A_h[1] - A_h[0]

nosim = "--nosim" in sys.argv
print("\nEq  mu        Apred_tab Apred_own  Tpred_tab Tpred(3.34) 2pi/Omega(3.34)  Anum_tab Anum_own  Tnum_tab Tnum_own")
for (n, mu, Ap, An, Tp, Tn) in TAB:
    d = info[n]
    off = mu - d["mu_h"]
    if abs(round(off, 3) - off) < 1e-7:  # rows printed as mu_n - 0.002 etc. rounded to 7 decimals
        mu = d["mu_h"] + round(off, 3)
    eps = np.sqrt((mu - d["mu_h"]) / d["kappa"])
    Ta = 2*np.pi/d["w"] * (1 + d["T2"]*eps**2)
    Tb = 2*np.pi / (d["w"] * (1 - d["T2"]*eps**2))
    line = f"E{n} {mu:.7f} {Ap:.6f} {2*eps:.6f}  {Tp:.6f} {Ta:.6f} {Tb:.6f} [dA={2*eps-Ap:+.1e} dT(3.34)={Ta-Tp:+.1e} dT(2pi/Om)={Tb-Tp:+.1e}]"
    if not nosim:
        A1, T1, dr1 = sim(d["xn"], mu, eps, 20000.0, 600.0)          # start on predicted orbit, long transient
        ttr = 15400.0 if abs(mu - info[1]["mu_h"] + 0.002) < 1e-9 else 4600.0
        A2, T2_, dr2 = sim(d["xn"], mu, 0.01, ttr, 600.0)          # start near equilibrium, paper transient
        line += f"  {An:.6f} {A1:.6f}  {Tn:.6f} {T1:.6f} (drift {dr1:.1e}) | near-eq,paper-transient: A={A2:.6f} T={T2_:.6f} (drift {dr2:.1e})"
    print(line, flush=True)
