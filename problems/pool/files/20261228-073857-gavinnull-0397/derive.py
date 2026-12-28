# Independent check of Kudaibergenov & Syzdykova (2025), J. Phys.: Conf. Ser. 3027 012028.
# Printed Eq. (1) with power k=1 (|q|^2):
#   i q_t + b1 q_xx + b2 q|q|^2 - i b3 q_x + i nu q_xxx - i g (q|q|^2)_x - i l q (|q|^2)_x = 0
# Ansatz Eq. (6): q = exp(i(a x + b t)) Q(xi), xi = x + c t, Q real.
import sympy as sp
import numpy as np

x, t, a, b, c, b1, b2, b3, nu, g, l = sp.symbols('x t a b c beta1 beta2 beta3 nu gamma lambda', real=True)
xi = sp.Symbol('xi', real=True)
Q = sp.Function('Q', real=True)

def lhs(q, qc, b2v):
    # q and its conjugate given separately so that everything stays polynomial
    mod2 = q * qc
    return (sp.I * sp.diff(q, t) + b1 * sp.diff(q, x, 2) + b2v * q * mod2
            - sp.I * b3 * sp.diff(q, x) + sp.I * nu * sp.diff(q, x, 3)
            - sp.I * g * sp.diff(q * mod2, x) - sp.I * l * q * sp.diff(mod2, x))

ph = sp.exp(sp.I * (a * x + b * t))
Qx = Q(x + c * t)
E = sp.expand(sp.simplify(lhs(ph * Qx, Qx / ph, b2) / ph))
E = E.subs(x + c * t, xi)
E = sp.expand(E.doit())
Qs = sp.Symbol('Q', real=True); Q1, Q2, Q3 = sp.symbols('Q1 Q2 Q3', real=True)
def tosym(e):
    e = e.subs(sp.Derivative(Q(xi), (xi, 3)), Q3).subs(sp.Derivative(Q(xi), (xi, 2)), Q2)
    e = e.subs(sp.Derivative(Q(xi), xi), Q1).subs(Q(xi), Qs)
    return sp.expand(e)
E = tosym(E)
re = sp.expand(sp.re(E)); im = sp.expand(sp.im(E))
print("REAL part:", sp.collect(re, [Q2, Qs**3, Qs], evaluate=True))
print("IMAG part:", sp.collect(im, [Q3, Q1, Qs**2 * Q1], evaluate=True))
# Real part divided by coefficient of Q'' -> compare with Eq. (7)
cQ2 = re.coeff(Q2); print("real: coeff Q'' =", cQ2)
print("real: Q^3 coeff / coeff Q'' =", sp.simplify(re.coeff(Qs, 3) / cQ2))
print("real: Q coeff / coeff Q'' =", sp.simplify(re.coeff(Qs, 1) / cQ2))
# Imag part: integrate once (terms are Q''' , Q', Q^2 Q') -> nu Q'' + (...) Q + (...) Q^3/3
cQ3 = im.coeff(Q3); cQ1 = im.coeff(Q1).subs(Qs, 0); cQQ1 = sp.expand(im - cQ3 * Q3 - cQ1 * Q1).coeff(Q1).coeff(Qs, 2)
print("imag integrated: Q coeff/nu =", sp.simplify(cQ1 / cQ3), "; Q^3 coeff/nu =", sp.simplify(cQQ1 / 3 / cQ3))
# Compatibility: Q coefficients equal -> b ; Q^3 coefficients equal -> beta2
bsol = sp.solve(sp.Eq(re.coeff(Qs, 1) / cQ2, cQ1 / cQ3), b)[0]
b2sol = sp.solve(sp.Eq(re.coeff(Qs, 3) / cQ2, cQQ1 / 3 / cQ3), b2)[0]
print("b (mine) =", sp.factor(bsol))
b_eq9 = a**3 * nu + b3 * a - b1 * a**2 - (c + 2 * a * b1 - b3 - 3 * a**2 * nu) * (b1 - 3 * a * nu) / nu
print("b mine - Eq.(9) =", sp.simplify(bsol - b_eq9))
print("beta2 (mine) =", sp.factor(b2sol))
k = 1
b2_eq10 = -(b1 * (g + 2 * k * g + 2 * l * k) - 4 * a * nu * g * (2 * k + 1) - 6 * a * nu * l * k) / (2 * k * nu + nu)
b2_rec = (-b1 * (3 * g + 2 * l) + 6 * a * nu * (g + l)) / (3 * nu)
print("beta2 mine - record formula =", sp.simplify(b2sol - b2_rec))
print("beta2 mine - Eq.(10) =", sp.simplify(b2sol - b2_eq10))
# With the sign of gamma*a in Eq.(7) flipped (i.e. Eq.(7) literally: (beta2 - gamma a))
b2_lit = sp.solve(sp.Eq((b2 - g * a) / (b1 - 3 * a * nu), cQQ1 / 3 / cQ3), b2)[0]
print("beta2 from literal Eq.(7) =", sp.factor(b2_lit), "; minus Eq.(10):", sp.simplify(b2_lit - b2_eq10))

# Sech solution, general kappa: Q = A sech(kappa xi)
kap, A = sp.symbols('kappa A', positive=True)
Qsech = A * sp.sech(kap * xi)
ode8 = sp.diff(Qsech, xi, 2) + (cQ1 / cQ3) * Qsech + (cQQ1 / 3 / cQ3) * Qsech**3
ode8 = sp.simplify(ode8.rewrite(sp.exp))
A2 = -6 * nu * kap**2 / (3 * g + 2 * l)
c_s = 3 * a**2 * nu - 2 * a * b1 + b3 - nu * kap**2
chk = sp.simplify((ode8.subs({A: sp.sqrt(A2), c: c_s})).rewrite(sp.exp))
print("sech ODE (8) residual with A^2=-6 nu k^2/(3g+2l), c=3a^2nu-2a b1+b3-nu k^2:", sp.simplify(chk))
Nint = sp.integrate(A2 * sp.sech(kap * xi)**2, (xi, -sp.oo, sp.oo))
print("norm N =", sp.simplify(Nint))

# Figure parameters
fig = {a: 1, l: 1, b1: 1, b3: 1, g: 1, nu: sp.Rational(1, 2)}
print("Fig: 6nu/(3g+2l) =", (6 * nu / (3 * g + 2 * l)).subs(fig),
      " beta2 Eq10 =", b2_eq10.subs(fig), " beta2 mine =", b2sol.subs(fig))

# ---------- numerical PDE residual of the full solution ----------
def make(params, b2val, kapv):
    p = dict(params)
    p[b2] = b2val
    A2v = float(A2.subs(p).subs(kap, kapv)); cv = float(c_s.subs(p).subs(kap, kapv))
    p[c] = cv
    bv = float(bsol.subs(p)); p[b] = bv
    return p, np.sqrt(A2v), cv, bv

def qfun(X, T, p, Av, cv, bv, kapv):
    return Av / np.cosh(kapv * (X + cv * T)) * np.exp(1j * (float(p[a]) * X + bv * T))

def residual_fd(params, b2val, kapv, h, L=30.0):
    p, Av, cv, bv = make(params, b2val, kapv)
    P = {s: float(v) for s, v in p.items()}
    X = np.arange(-L, L + h / 2, h)
    T0 = 0.0
    # 4th-order central differences in x and t (stencil +-2h)
    def q(Xs, Ts): return qfun(Xs, Ts, P, Av, cv, bv, kapv)
    ht = h
    qt = (-q(X, T0 + 2 * ht) + 8 * q(X, T0 + ht) - 8 * q(X, T0 - ht) + q(X, T0 - 2 * ht)) / (12 * ht)
    def dx(f, n):
        if n == 1: return (-f(X + 2 * h) + 8 * f(X + h) - 8 * f(X - h) + f(X - 2 * h)) / (12 * h)
        if n == 2: return (-f(X + 2 * h) + 16 * f(X + h) - 30 * f(X) + 16 * f(X - h) - f(X - 2 * h)) / (12 * h * h)
        if n == 3: return (-f(X + 3 * h) + 8 * f(X + 2 * h) - 13 * f(X + h) + 13 * f(X - h) - 8 * f(X - 2 * h) + f(X - 3 * h)) / (8 * h**3)
    f0 = lambda Xs: q(Xs, T0)
    g1 = lambda Xs: q(Xs, T0) * np.abs(q(Xs, T0))**2
    m2 = lambda Xs: np.abs(q(Xs, T0))**2
    qq = q(X, T0)
    R = (1j * qt + P[b1] * dx(f0, 2) + P[b2] * qq * np.abs(qq)**2 - 1j * P[b3] * dx(f0, 1)
         + 1j * P[nu] * dx(f0, 3) - 1j * P[g] * dx(g1, 1) - 1j * P[l] * qq * dx(m2, 1))
    return np.max(np.abs(R)), np.sqrt(h * np.sum(np.abs(R)**2))

def residual_exact(params, b2val, kapv, L=30.0, n=6001):
    # exact derivatives via sympy lambdify
    p, Av, cv, bv = make(params, b2val, kapv)
    qe = sp.sqrt(A2.subs(p).subs(kap, kapv)) * sp.sech(kapv * (x + p[c] * t)) * sp.exp(sp.I * (p[a] * x + p[b] * t))
    qce = sp.sqrt(A2.subs(p).subs(kap, kapv)) * sp.sech(kapv * (x + p[c] * t)) * sp.exp(-sp.I * (p[a] * x + p[b] * t))
    Rexpr = lhs(qe, qce, b2val).subs({s: v for s, v in p.items() if s not in (b2,)})
    f = sp.lambdify((x, t), Rexpr, 'numpy')
    X = np.linspace(-L, L, n)
    return np.max(np.abs(f(X, 0.0 * X)))

P1 = {a: sp.Rational(1, 2), b1: 1, b3: sp.Rational(3, 10), nu: sp.Rational(1, 2), g: -1, l: sp.Rational(-1, 2)}
for name, params, kapv in [("P1(mine) a=0.5,b1=1,b3=0.3,nu=0.5,g=-1,l=-0.5,kappa=1", P1, 1.0),
                           ("P1(mine) same, kappa=1.3", P1, 1.3),
                           ("control a=0 (gamma*a=0)", {**P1, a: 0}, 1.0),
                           ("control gamma=0 (l=-1)", {**P1, g: 0, l: -1}, 1.0)]:
    b2m = float(b2sol.subs(params)); b2p = float(b2_eq10.subs(params))
    print("\n==", name, " beta2 mine =", b2m, " beta2 Eq10 =", b2p, " diff =", b2m - b2p,
          " -2*a*gamma =", float(-2 * params[a] * params[g]))
    print("  exact-derivative residual max: mine %.3e  Eq10 %.3e" % (residual_exact(params, b2m, kapv), residual_exact(params, b2p, kapv)))
    for h in [0.02, 0.01, 0.005]:
        rm = residual_fd(params, b2m, kapv, h); rp = residual_fd(params, b2p, kapv, h)
        print("  FD h=%.3f  mine: max %.3e L2 %.3e | Eq10: max %.3e L2 %.3e" % (h, rm[0], rm[1], rp[0], rp[1]))

# ---------- norm budget extension ----------
# add i*V(x) ... : i q_t + ... + V q + i delta q + i eta q|q|^2 (Im beta2 = eta)
# dN/dt = int (q* q_t + c.c.) ; check each conservative term gives a total derivative, extra terms give the stated rates
qq, qcs = sp.symbols('q qc')
f = sp.Function('f')(x); fc = sp.Function('fc')(x)
V, dl, eta = sp.symbols('V delta eta', real=True)
Vx = sp.Function('V', real=True)(x)
terms = {
    'beta1 q_xx': b1 * sp.diff(f, x, 2), '-i beta3 q_x': -sp.I * b3 * sp.diff(f, x),
    'i nu q_xxx': sp.I * nu * sp.diff(f, x, 3), '-i g (q|q|^2)_x': -sp.I * g * sp.diff(f * f * fc, x),
    '-i l q(|q|^2)_x': -sp.I * l * f * sp.diff(f * fc, x), 'beta2r q|q|^2': b2 * f * f * fc,
    'V(x) q': Vx * f, 'i delta q': sp.I * dl * f, 'i eta q|q|^2': sp.I * eta * f * f * fc}
conj = lambda e: e.subs({f: fc, fc: f}, simultaneous=True).subs(sp.I, -sp.I)
for nm, T in terms.items():
    # i q_t + T = 0 -> q_t = i T ; density rate = fc*q_t + f*conj(q_t)
    rate = sp.expand(fc * sp.I * T + f * conj(sp.I * T))
    # test whether rate is a total x-derivative by checking variational derivative w.r.t. f and fc vanishes
    from sympy.calculus.euler import euler_equations
    ee = euler_equations(rate, [f, fc], x)
    tot = all(sp.simplify(e.lhs) == 0 for e in ee)
    print("%-18s rate density = %s ; total derivative: %s" % (nm, sp.simplify(rate), tot))
