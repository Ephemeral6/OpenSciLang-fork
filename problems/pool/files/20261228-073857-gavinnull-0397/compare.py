# Evaluate the record's parameter sets with my own code (derive.py functions), not with the record's check.py.
import sys, types
import numpy as np, sympy as sp
src = open('derive.py').read().split('P1 = {a:')[0]   # reuse symbolic derivation + residual functions only
ns = {}
exec(src, ns)
a, b1, b3, nu, g, l = (ns[k] for k in ('a', 'b1', 'b3', 'nu', 'g', 'l'))
b2sol, b2_eq10, A2, c_s, bsol, kap, c = (ns[k] for k in ('b2sol', 'b2_eq10', 'A2', 'c_s', 'bsol', 'kap', 'c'))
rex, rfd = ns['residual_exact'], ns['residual_fd']
R = sp.Rational
P1 = {a: 1, b1: 1, b3: 1, nu: R(1, 2), g: -1, l: R(-1, 2)}
def info(p, kv):
    A2v = A2.subs(p).subs(kap, kv); cv = c_s.subs(p).subs(kap, kv)
    bv = sp.simplify(bsol.subs(p).subs(c, cv))
    return A2v, cv, bv, sp.nsimplify(b2sol.subs(p)), sp.nsimplify(b2_eq10.subs(p)), -12 * p[nu] * kv / (3 * p[g] + 2 * p[l])
for name, p, kv in [("P1", P1, 1), ("P2 kappa=2", P1, 2), ("P3 a=0", {**P1, a: 0}, 1)]:
    A2v, cv, bv, bm, bp, N = info(p, kv)
    print(name, ": A^2 =", A2v, " c =", cv, " b =", bv, " beta2 mine =", bm, " beta2 Eq10 =", bp, " N =", N)
    print("   exact-derivative max residual: mine %.3e  Eq10 %.3e" % (rex(p, float(bm), float(kv)), rex(p, float(bp), float(kv))))
    for h in (0.01, 0.005):
        print("   FD4 h=%.3f max residual: mine %.3e  Eq10 %.3e" % (h, rfd(p, float(bm), float(kv), h)[0], rfd(p, float(bp), float(kv), h)[0]))
print("R2 analytic |2 a gamma| |A|^3 =", float(2 * 1 * 1 * R(3, 4)**R(3, 2)), " = 3*sqrt(3)/4 =", 3 * np.sqrt(3) / 4)
# R3: kappa=2 profile with kappa=1 amplitude A^2=3/4 (beta2 mine, c,b of kappa=2)
p = {s: float(v) for s, v in P1.items()}
A2_2, c2, bb2, bm2, _, _ = info(P1, 2)
X = np.linspace(-30, 30, 60001)
x, t = sp.symbols('x t', real=True)
def resid_profile(Av, kv, cv, bv, b2v):
    qe = Av * sp.sech(kv * (x + cv * t)) * sp.exp(sp.I * (p[a] * x + bv * t))
    qce = Av * sp.sech(kv * (x + cv * t)) * sp.exp(-sp.I * (p[a] * x + bv * t))
    Rr = ns['lhs'](qe, qce, b2v).subs({b1: p[b1], b3: p[b3], nu: p[nu], g: p[g], l: p[l]})
    f = sp.lambdify((x, t), Rr, 'numpy')
    return np.max(np.abs(f(X, 0 * X)))
print("R3 kappa=2 with A^2=3/4: max residual %.4f ; with A^2=3: %.3e" % (
    resid_profile(np.sqrt(0.75), 2.0, float(c2), float(bb2), float(bm2)),
    resid_profile(np.sqrt(3.0), 2.0, float(c2), float(bb2), float(bm2))))
# Norm budget on P1 profile at t=0 (trapezoid on fine grid): delta, eta
A = np.sqrt(0.75); q0 = A / np.cosh(X); dx = X[1] - X[0]
N = np.trapezoid(np.abs(q0)**2, dx=dx)
print("N = %.12f ; -2*0.1*N = %.12f ; -2*0.1*int|q|^4 = %.12f (4/3 A^4 form: %.12f)" % (
    N, -0.2 * N, -0.2 * np.trapezoid(np.abs(q0)**4, dx=dx), -0.2 * 4 / 3 * A**4))
