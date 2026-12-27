"""Independent check of legacy-984b3196d945 (Lazureanu 2023, Mathematics 11, 4468, eq. (10)).
c = -1, d = 2, mu1 = -r^2, b = mu2.  Requires sympy, numpy, scipy."""
from fractions import Fraction as Fr
import itertools
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

x, y, z, r, b, d, c, lam = sp.symbols('x y z r b d c lam', real=True)
ok = {}

def field(dd, cc=-1):
    return [y, z, -r**2 + b*y + cc*z + x**2 + dd*x*y]          # eq. (10), mu1=-r^2, mu2=b

def ddt(expr, f):
    return sum(sp.diff(expr, s)*fs for s, fs in zip((x, y, z), f))

# ---- Q1: Hopf condition from the Jacobian at E- = (-r,0,0), general c,d
J = sp.Matrix(field(d, c)).jacobian([x, y, z]).subs({x: -r, y: 0, z: 0})
P = sp.expand((lam*sp.eye(3) - J).det())
a2, a1, a0 = [P.coeff(lam, k) for k in (2, 1, 0)]
hopf = sp.expand(a2*a1 - a0)
print("Q1 P_E-(lam) =", P)
print("Q1 a2*a1-a0 =", hopf, "; paper: c*mu2-(2+c*d)*r =", sp.expand(c*b - (2 + c*d)*r))
ok['Q1 Hopf curve'] = sp.simplify(hopf - (c*b - (2 + c*d)*r)) == 0 and sp.simplify(hopf.subs({c: -1, d: 2}) + b) == 0

# ---- Q2: identities
def identities(vexpr, dd):
    f = field(dd)
    E = y**2/2 + r**2*x - x**3/3
    W = vexpr**2/2 - b*E
    return (sp.simplify(ddt(vexpr, f) - (-vexpr + b*y)),
            sp.simplify(ddt(E, f) - y*vexpr),
            sp.simplify(ddt(W, f) + vexpr**2))
v = z - x**2 + r**2
res = identities(v, 2)
print("Q2 residuals (v', E', W') d=2:", res)
ok['Q2 identities d=2'] = all(e == 0 for e in res)
resN1 = identities(z - x**2 - r**2, 2)
print("N1 residuals with v=z-x^2-r^2:", resN1)
ok['N1 wrong v detected'] = any(e != 0 for e in resN1)
Wd = sp.simplify(ddt(v**2/2 - b*(y**2/2 + r**2*x - x**3/3), field(d)))
print("Q5 general d: W' =", sp.factor(Wd), "; minus claimed:", sp.simplify(Wd - (-v**2 + (d-2)*x*y*v)))
ok['Q5 general-d formula'] = sp.simplify(Wd - (-v**2 + (d-2)*x*y*v)) == 0
pt = {r: sp.Rational(1, 2), x: 1, y: 1, z: 1, b: 0}
vals = [Wd.subs(pt).subs(d, k) for k in (2, 3)]
print("Q5 point values d=2,3:", vals)
ok['Q5 point values'] = vals == [sp.Rational(-1, 16), sp.Rational(3, 16)]

# ---- Q4: characteristic polynomial for c=-1,d=2, Routh, crossing speed
P2 = sp.expand(P.subs({c: -1, d: 2}))
ok['Q4 P'] = sp.expand(P2 - (lam**3 + lam**2 + (2*r - b)*lam + 2*r)) == 0
ok['Q4 factor at b=0'] = sp.expand(P2.subs(b, 0) - (lam + 1)*(lam**2 + 2*r)) == 0
print("Q4 Routh a2*a1-a0 (c=-1,d=2) =", sp.expand(hopf.subs({c: -1, d: 2})))
def maxre(bb, rr, const=1):
    return max(np.roots([1, 1, 2*rr - bb, const*2*rr]).real)
rr = 0.5
print("Q4 max Re root r=1/2, b=-0.1,0,0.1:", [round(maxre(bb, rr), 12) for bb in (-0.1, 0, 0.1)])
signs_ok = maxre(-0.1, rr) < 0 and abs(maxre(0, rr)) < 1e-12 and maxre(0.1, rr) > 0
h = 1e-6
speed = {}
for rr in (0.5, 0.2, 2.0):
    speed[rr] = (maxre(h, rr) - maxre(-h, rr))/(2*h)
    print(f"Q4 r={rr}: numeric dRe/db={speed[rr]:.10f}  formula 1/(2(1+2r))={1/(2*(1+2*rr)):.10f}")
ok['Q4 Routh signs + speed'] = signs_ok and all(abs(s - 1/(2*(1+2*q))) < 1e-6 for q, s in speed.items())
# N3: wrong sign of constant term
print("N3 const -2r, b=-0.1: max Re =", round(maxre(-0.1, 0.5, const=-1), 6))
ok['N3 wrong const detected'] = maxre(-0.1, 0.5, const=-1) > 0

# ---- Q6: integer encoding enumeration (own implementation, exact fractions)
def deriv(xx, yy, zz, rr, bb, dd):
    vv = zz - xx*xx + rr*rr
    return -vv*vv + (dd - 2)*xx*yy*vv
H = Fr(1, 2); cnt = 0; good = True; pmax = qmax = 0
for i, j, k, l, m in itertools.product(range(-4, 5), range(-1, 2), range(-4, 5), range(1, 5), range(-1, 2)):
    xx, yy, zz, rr, bb = (n*H for n in (i, j, k, l, m))
    X, Z, R = 2*abs(xx), 2*zz + 4, 2*rr
    assert X.denominator == Z.denominator == R.denominator == 1
    p, q = 2*Z + R*R, X*X + 8
    pmax, qmax = max(pmax, p), max(qmax, q)
    good &= (p - q == 4*(zz - xx*xx + rr*rr)) and ((p - q)**2 == -16*deriv(xx, yy, zz, rr, bb, 2))
    cnt += 1
print(f"Q6 {cnt} grid points, all ok={good}, max p={pmax}, max q={qmax}")
ok['Q6 encoding'] = good and pmax <= 32 and qmax <= 32

# ---- Q3 numerics
def rhs(dd, bb, rr):
    return lambda t, u: [u[1], u[2], u[0]**2 - rr**2 - u[2] + (bb + dd*u[0])*u[1]]
def vW(u, bb, rr):
    vv = u[2] - u[0]**2 + rr**2
    return vv, vv**2/2 - bb*(u[1]**2/2 + rr**2*u[0] - u[0]**3/3)
tol = dict(rtol=1e-12, atol=1e-13, method='DOP853')
rr = 0.5
ev = lambda t, u: u[1]; ev.direction = 1
# b=0 on v=0: closed orbits, period depends on amplitude
per = []
closed = True
for dlt in (0.01, 0.1, 0.3, 0.6):
    x0 = -rr + dlt; u0 = [x0, 0.0, x0**2 - rr**2]
    s = solve_ivp(rhs(2, 0.0, rr), (0, 200), u0, events=ev, dense_output=True, **tol)
    te = s.t_events[0]; ue = s.y_events[0]
    T = np.diff(te)[:3]
    gap = max(np.linalg.norm(ue[k] - ue[0]) for k in range(1, min(4, len(ue))))
    per.append(T.mean()); closed &= gap < 1e-7
    print(f"Q3 b=0 delta={dlt}: periods {np.round(T, 8)}, return gap {gap:.2e}")
print("Q3 linear period 2pi/sqrt(2r) =", round(2*np.pi/np.sqrt(2*rr), 8))
ok['Q3 b=0 center family'] = closed and abs(per[0] - 2*np.pi/np.sqrt(2*rr)) < 1e-3 and per[-1] > per[0] + 0.1
# b != 0: W decreases strictly, no closure
mono = True
for bb in (-0.05, 0.05):
    x0 = -rr + 0.1; u0 = [x0, 0.0, x0**2 - rr**2]
    s = solve_ivp(rhs(2, bb, rr), (0, 60), u0, events=ev, dense_output=True, **tol)
    Ws = np.array([vW(s.y[:, k], bb, rr)[1] for k in range(s.y.shape[1])])
    ue = s.y_events[0]
    dist = [np.hypot(*(ue[k][[0, 2]] - [-rr, 0])) for k in range(min(5, len(ue)))]
    inc = np.max(np.diff(Ws))
    mono &= inc <= 1e-12
    print(f"Q3 b={bb}: max dW step {inc:.2e}; distance from E- at successive y=0 crossings {np.round(dist, 6)}")
ok['Q3 b!=0 W monotone'] = mono
# N4: start off v=0 at b=0, v should decay like exp(-t)
u0 = [-rr + 0.1, 0.0, (-rr + 0.1)**2 - rr**2 + 0.01]
s = solve_ivp(rhs(2, 0.0, rr), (0, 10), u0, t_eval=[0, 5, 10], **tol)
vv = [vW(s.y[:, k], 0.0, rr)[0] for k in range(3)]
print("N4 v(0),v(5),v(10) =", vv, " expected", [0.01*np.exp(-t) for t in (0, 5, 10)])
ok['N4 v decays e^-t'] = all(abs(vv[k] - 0.01*np.exp(-t)) < 1e-9 for k, t in enumerate((0, 5, 10)))
# N2: d=3 (c=-1): Hopf curve b = (d-2) r = r. Search for isolated periodic orbits with a
# Poincare map on y=0 (upward) and Newton (fsolve); compare with d=2 near b=0.
from scipy.optimize import fsolve
print("N2 Hopf curve for d=3:", sp.solve(sp.Eq(hopf.subs({c: -1, d: 3}), 0), b))
def pmap(sv, dd, bb):
    f = rhs(dd, bb, rr)
    s0 = solve_ivp(f, (0, 0.5), [sv[0], 0, sv[1]], **tol)
    e = lambda t, u: u[1]; e.direction = 1; e.terminal = True
    s1 = solve_ivp(f, (0, 100), s0.y[:, -1], events=e, **tol)
    ue = s1.y_events[0][0]
    return np.array([ue[0], ue[2]]), s1.t_events[0][0] + 0.5
cyc = []
for bb in (0.499, 0.498, 0.496, 0.494):
    g = np.array([-rr, 0]) + np.array([-0.08, 0.087])*np.sqrt((rr - bb)/0.002)
    sv = fsolve(lambda q: pmap(q, 3, bb)[0] - q, g, xtol=1e-12)
    res_ = np.linalg.norm(pmap(sv, 3, bb)[0] - sv); A = np.linalg.norm(sv - [-rr, 0])
    cyc.append((res_, A, A**2/(rr - bb)))
    print(f"N2 d=3 b={bb}: periodic point {np.round(sv, 8)}, residual {res_:.1e}, amplitude {A:.6f}, amp^2/(r-b) {A**2/(rr-bb):.4f}, T {pmap(sv, 3, bb)[1]:.6f}")
ok['N2 d=3 isolated (subcritical) cycles found'] = all(c_[0] < 1e-10 and c_[1] > 0.05 for c_ in cyc)
# same search for d=2: any converged fixed point must be E- itself
far = []
for bb in (-0.002, -0.01, 0.002, 0.01):
    for a in (0.05, 0.1, 0.2):
        try:
            sv, info, ier, msg = fsolve(lambda q: pmap(q, 2, bb)[0] - q, np.array([-rr - a, a]), xtol=1e-12, full_output=True)
            res_ = np.linalg.norm(pmap(sv, 2, bb)[0] - sv)
        except Exception:
            continue
        if res_ < 1e-10:
            far.append(np.linalg.norm(sv - [-rr, 0]))
print(f"N2 d=2 control: {len(far)} converged Newton solves, max distance from E- {max(far) if far else float('nan'):.2e}")
ok['d=2 control: no nonconstant cycle found'] = (not far) or max(far) < 1e-6

print()
for k_, v_ in ok.items():
    print(("PASS " if v_ else "FAIL ") + k_)
