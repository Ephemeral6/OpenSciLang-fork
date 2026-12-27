"""Independent check of legacy-ad25293dd0c8 (Salas et al. 2022, Mathematics 10, 4000, eqs (1)-(13))."""
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from scipy.special import ellipj, ellipk
from scipy.integrate import solve_ivp

ok = {}
t, g, l, W2, A, w, m, cS = sp.symbols('t g l Omega2 A omega m c', positive=True)   # W2 = Omega^2

# ---- Q1: theta = 2 atan(u) in eq (1)
u = sp.Function('u')(t)
th = 2*sp.atan(u)
R1 = sp.diff(th, t, 2) + g/l*sp.sin(th) - sp.Rational(1, 2)*W2*sp.sin(2*th)
up, upp = sp.symbols('up upp')
S0 = g*u**3 + g*u - 2*l*up**2*u + l*upp*u**2 + l*W2*u**3 - l*W2*u + l*upp     # eq (6)
diff = sp.simplify(sp.expand_trig(R1.subs({sp.diff(u, t, 2): upp}).subs({sp.diff(u, t): up})) - 2/(l*(u**2 + 1)**2)*S0)
print("Q1 R1 - 2 S0/(l(u^2+1)^2) =", diff)
ok['Q1 eq (5)-(6)'] = diff == 0

# ---- Q2: substitute u = A c, (c')^2 = w(1-c^2)(1-m+m c^2), c'' = -w c (dn^2 - m sn^2) from eq (8)
sn2 = 1 - cS**2; dn2 = 1 - m*(1 - cS**2)
cp2 = w*dn2*sn2                      # (d cn/dt)^2 = w dn^2 sn^2
cpp = -w*cS*(dn2 - m*sn2)
def S0_of(Wsq, sign=+1):
    uu = A*cS
    return sp.expand(g*uu**3 + g*uu - 2*l*A**2*cp2*uu + l*A*cpp*uu**2 + sign*(l*Wsq*uu**3 - l*Wsq*uu) + l*A*cpp)
P = sp.Poly(S0_of(W2), cS)
print("Q2 S0 powers of cn present:", sorted(mon[0] for mon in P.monoms()))
C1, C3 = P.coeff_monomial(cS), P.coeff_monomial(cS**3)
ok['Q2 no cn^5'] = P.coeff_monomial(cS**5) == 0
paper9_3 = A*(A**2*g - 2*A**2*l*m*w + A**2*l*w + A**2*l*W2 - 2*l*m*w)
paper9_1 = A*(2*A**2*l*m*w - 2*A**2*l*w + g + 2*l*m*w - l*w - l*W2)
ok['Q2 eq (9)'] = sp.expand(C3 - paper9_3) == 0 and sp.expand(C1 - paper9_1) == 0
sol = sp.solve([C1, C3], [m, w], dict=True)
m10 = A**2*(A**2*g + A**2*l*W2 + g)/((A**4 - 1)*l*W2 + (A**2 + 1)**2*g)
w10 = g/l + (A**2 - 1)*W2/(A**2 + 1)
match = any(sp.simplify(s_[m] - m10) == 0 and sp.simplify(s_[w] - w10) == 0 for s_ in sol)
print("Q2 solutions of C1=C3=0:", sol)
ok['Q2 eq (10)'] = match
# N3: flip sign of the rotation term -> eq (10) no longer solves it
Pn = sp.Poly(S0_of(W2, sign=-1), cS)
resN3 = [sp.simplify(Pn.coeff_monomial(cS**k).subs({m: m10, w: w10})) for k in (1, 3)]
print("N3 flipped rotation sign, residual coefficients with eq (10):", resN3)
ok['N3 sign flip detected'] = any(r_ != 0 for r_ in resN3)

# ---- Q3 exact values
vals = {g: 1, l: 1, W2: sp.Rational(1, 4), A: sp.Rational(1, 2)}
mv, wv = sp.nsimplify(m10.subs(vals)), sp.nsimplify(w10.subs(vals))
print("Q3 m =", mv, " omega =", wv)
ok['Q3 m=21/85, omega=17/20'] = (mv, wv) == (sp.Rational(21, 85), sp.Rational(17, 20))

# ---- Q6 wrong m exact residuals
def S0_val(mm, cc):
    e = S0_of(W2).subs(vals).subs({w: wv, m: mm, cS: cc})
    return sp.nsimplify(e)
r1, rh = S0_val(sp.Rational(22, 85), 1), S0_val(sp.Rational(22, 85), sp.Rational(1, 2))
R1h = 2*rh/(1*(1 + (sp.Rational(1, 2)*sp.Rational(1, 2))**2)**2)
print("Q6 m=22/85: S0(c=1) =", r1, " S0(c=1/2) =", rh, " R1 =", R1h, "; correct m at c=1/2:", S0_val(mv, sp.Rational(1, 2)))
ok['Q6 wrong-m residuals'] = r1 == 0 and rh == sp.Rational(3, 640) and R1h == sp.Rational(12, 1445)

# ---- Q4/Q5 numerics
def closed(tt, AA, mm, ww):
    sn, cn, dn, _ = ellipj(np.sqrt(ww)*tt, mm)
    return 2*np.arctan(AA*cn)
def check_case(gg, ll, Om2, AA, label, mm=None, ww=None, nper=5):
    mm_true = AA**2*(AA**2*gg + AA**2*ll*Om2 + gg)/((AA**4 - 1)*ll*Om2 + (AA**2 + 1)**2*gg)
    ww_true = gg/ll + (AA**2 - 1)*Om2/(AA**2 + 1)
    mm = mm_true if mm is None else mm; ww = ww_true if ww is None else ww
    T = 4*ellipk(mm_true)/np.sqrt(ww_true)
    f = lambda s, y: [y[1], -gg/ll*np.sin(y[0]) + 0.5*Om2*np.sin(2*y[0])]
    ev = lambda s, y: y[0]; ev.direction = -1
    ts = np.linspace(0, nper*T, 4001)
    sol = solve_ivp(f, (0, nper*T), [2*np.arctan(AA), 0.0], t_eval=ts, events=ev, rtol=1e-12, atol=1e-14, method='DOP853')
    err = np.max(np.abs(sol.y[0] - closed(ts, AA, mm, ww)))
    te = sol.t_events[0]
    Tnum = np.mean(np.diff(te)) if len(te) > 1 else np.nan
    print(f"{label}: m={mm:.12f} omega={ww:.12f} max|theta_ODE - theta_cn| over {nper} periods = {err:.3e}; "
          f"T=4K/sqrt(w)={T:.12f}, T from ODE zero crossings={Tnum:.12f}, rel diff {abs(Tnum - T)/T:.1e}; "
          f"T_lin={2*np.pi/np.sqrt(gg/ll - Om2):.12f}")
    return err, T, Tnum
e0, T0, Tn0 = check_case(1.0, 1.0, 0.25, 0.5, "Q4 record case")
# analytic residual of eq (1) along the closed form, using exact derivatives of cn
mm, ww, AA = 21/85, 17/20, 0.5
tt = np.linspace(0, 3*T0, 2001); sn, cn, dn, _ = ellipj(np.sqrt(ww)*tt, mm)
uu = AA*cn; up_ = -AA*np.sqrt(ww)*sn*dn; upp_ = -AA*ww*cn*(dn**2 - mm*sn**2)
thd = 2*up_/(1 + uu**2); thdd = 2*upp_/(1 + uu**2) - 4*uu*up_**2/(1 + uu**2)**2
th_ = 2*np.arctan(uu)
res = np.max(np.abs(thdd + np.sin(th_) - 0.125*np.sin(2*th_)))
print(f"Q4 max |R1| along closed form (analytic derivatives) = {res:.2e}")
ok['Q4 closed form = ODE'] = e0 < 1e-8 and res < 1e-10
ok['Q5 period'] = abs(Tn0 - T0)/T0 < 1e-9 and T0 > 2*np.pi/np.sqrt(0.75)
print(f"N4 2K/sqrt(w) = {T0/2:.6f} vs ODE period {Tn0:.6f}")
ok['N4 half period detected'] = abs(Tn0 - T0/2)/T0 > 0.1
eP, _, _ = check_case(9.81, 10.0, (1/120)**2, np.tan(np.pi/16), "control paper parameters (9.81,10,1/120,pi/8,0)")
ok['control paper case'] = eP < 1e-8
eN1, _, _ = check_case(1.0, 1.0, 0.25, 0.5, "N1 m passed as modulus (parameter m^2)", mm=(21/85)**2)
eN2, _, _ = check_case(1.0, 1.0, 0.25, 0.5, "N2 m=22/85", mm=22/85)
ok['N1 modulus confusion detected'] = eN1 > 1e-3
ok['N2 wrong m detected'] = eN2 > 1e-3

print()
for k_, v_ in ok.items():
    print(("PASS " if v_ else "FAIL ") + k_)
