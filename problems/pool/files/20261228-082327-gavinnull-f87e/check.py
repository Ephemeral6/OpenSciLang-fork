"""Independent check: integrate Eq. (10) of Maggiolo, Picano, Toschi (arXiv:2107.11149v1 / PRE 104, 045103)
in dimensionless time t* = t/t0, t0 = mu1/dp0, with pc_eff = C(t) pc and dp0 = C0 pc:
    dm/dt* = K* (1 - C/C0) / m
and compare with Eq. (11): m^2 = K* * int_0^t* (1 - C/C0) dt*.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

# 1) Dimensional reduction of Eq. (10): dm/dt = K*/m * dp0/mu1 * (1 - pc_eff/dp0)
t, K, mu1, dp0, pc, C, C0, m0, ts = sp.symbols("t K mu1 dp0 pc C C0 m0 tstar", positive=True)
m = sp.Function("m")
rhs10 = K / m(t) * dp0 / mu1 * (1 - C * pc / dp0)
rhs10 = rhs10.subs(dp0, C0 * pc)
t0 = mu1 / (C0 * pc)
# dm/dt* = t0 * dm/dt
print("dm/dt* =", sp.simplify(t0 * rhs10))

# 2) Exact solution for constant C
Ks = sp.Symbol("Kstar", positive=True)
mm = sp.Function("mm")
ode = sp.Eq(mm(ts).diff(ts), Ks * (1 - C / C0) / mm(ts))
sol = sp.dsolve(ode, mm(ts), ics={mm(0): m0})
sol = sol if not isinstance(sol, list) else [s for s in sol if s.rhs.subs(ts, 0) == m0][0]
print("dsolve:", sol)
print("m^2 =", sp.expand(sol.rhs**2))
print("m^2 - m0^2 - K* (1-C/C0) t* =", sp.simplify(sol.rhs**2 - m0**2 - Ks * (1 - C / C0) * ts))
print("m^2 - m0^2 - 2 K* (1-C/C0) t* =", sp.simplify(sol.rhs**2 - m0**2 - 2 * Ks * (1 - C / C0) * ts))

# 3) What ODE does Eq. (11) imply? m^2 = K* int(1-C/C0) -> 2 m dm/dt* = K*(1-C/C0)
print("Eq.(11) implies dm/dt* = K*(1-C/C0)/(2m); ratio to Eq.(10) RHS = 1/2")

# 4) Numerical check, constant and time-varying C(t)
def run(Kstar, C0v, Cfun, m0v, T):
    f = lambda s, y: [Kstar * (1 - Cfun(s) / C0v) / y[0]]
    r = solve_ivp(f, (0, T), [m0v], rtol=1e-12, atol=1e-14, dense_output=True)
    tt = np.linspace(0, T, 11)
    mnum = r.sol(tt)[0]
    I = np.array([solve_ivp(lambda s, y: [1 - Cfun(s) / C0v], (0, x), [0.0], rtol=1e-12, atol=1e-14).y[0, -1] if x > 0 else 0.0 for x in tt])
    a = mnum**2 - m0v**2
    return tt, a, Kstar * I

cases = [
    ("const C=1, C0=2, K*=0.5, m0=1", 0.5, 2.0, lambda s: 1.0, 1.0, 10.0),
    ("const C=0 (Lucas-Washburn), C0=2, K*=1, m0=1e-6", 1.0, 2.0, lambda s: 0.0, 1e-6, 5.0),
    ("C(t)=1.5(1-exp(-t)), C0=2, K*=0.3, m0=0.5", 0.3, 2.0, lambda s: 1.5 * (1 - np.exp(-s)), 0.5, 8.0),
]
for name, Kstar, C0v, Cfun, m0v, T in cases:
    tt, a, eq11 = run(Kstar, C0v, Cfun, m0v, T)
    mask = tt > 0
    ratio = a[mask] / eq11[mask]
    print(f"{name}: (m^2-m0^2)/[K* int(1-C/C0)] min={ratio.min():.12f} max={ratio.max():.12f}")
    rel2 = np.max(np.abs(a[mask] - 2 * eq11[mask]) / np.abs(2 * eq11[mask]))
    rel1 = np.max(np.abs(a[mask] - eq11[mask]) / np.abs(eq11[mask]))
    print(f"   max rel err vs 2*K*int: {rel2:.2e} ; vs Eq.(11) K*int: {rel1:.2e}")

# 5) Breakthrough time from step 2 (m(tb*) = M): tb* = (M^2 - m0^2) / (2 K* (1 - C/C0)), and ratio C=2 vs C=1
M = sp.Symbol("M", positive=True)
tb = lambda Cv, m0v=m0: (M**2 - m0v**2) / (2 * Ks * (1 - Cv / C0))
print("tb*(C=2)/tb*(C=1) =", sp.factor(sp.simplify(tb(2) / tb(1))))
R = sp.Rational
for C0v in [R(3, 2), 2, 3, 4, 10]:
    row = []
    for Cv in (1, 2):
        row.append(tb(Cv, 0).subs({M: 4, Ks: 1, C0: C0v}) if Cv < C0v else None)
    eq11 = (16 / (1 - R(1) / C0v)) if 1 < C0v else None
    print(f"M=4,K*=1,m0->0+, C0={C0v}: tb_opp(C=1)={row[0]}, tb_ali(C=2)={row[1]}, Eq.(11)-based tb_opp={eq11}")
print("M=4,K*=1,C0=3,m0=1: tb(C=1)=", tb(1, 1).subs({M: 4, Ks: 1, C0: 3}), " tb(C=2)=", tb(2, 1).subs({M: 4, Ks: 1, C0: 3}))

# 6) Table I (arXiv v1 p.5) arithmetic: 1/(zeta*ld)
for name, z, ld, listed in [("Random", 0.03, 9.3, 3.6), ("Random", 0.06, 7.6, 2.2), ("Random", 0.10, 6.9, 1.5),
                            ("Crystal-like", 0.03, 16, 2), ("Crystal-like", 0.06, 8, 2), ("Crystal-like*", 0.06, 4, 4)]:
    print(f"{name} zeta={z} ld={ld}: 1/(zeta ld)={1/(z*ld):.4f} (table {listed})")
