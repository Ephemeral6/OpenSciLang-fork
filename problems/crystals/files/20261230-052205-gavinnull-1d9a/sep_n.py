"""Separation threshold of Bai's positive-type minorant for N atoms per cell.

Exact rational arithmetic (sympy).  For an N-atom periodic configuration,
positive definiteness gives sum_{i,j} sum_v f(|v+t_j-t_i|^2) >= 0, hence
2N E >= -N f(0) + 2 (V - f)(s) whenever one (unordered) pair per cell has
squared distance s.  So E < -8.61 forces (V-f)(s) < kappa_N := N (f(0)/2 - 8.61).
We find the largest s_N with (V-f) > kappa_N on (0, s_N), using
(V-f)(s) s^6 q^14 = R(s) := (1-2s^3) q^14 - s^6 sum c_k q^(14-k), q = 1+s/2.
"""
from fractions import Fraction as Fr
import sympy as sp

C = [-2320782, 127868185, -3042049079, 35697808166, -238556006033,
     976925960513, -2552921214459, 4328357747576, -4733988520972,
     3221599236779, -1241074454258, 206895100741]           # 10^6 c_k, k=3..14
c = {k: sp.Rational(C[k - 3], 10**6) for k in range(3, 15)}
s = sp.symbols('s')
q = 1 + s / 2
f0 = sum(c.values())
R = sp.expand((1 - 2 * s**3) * q**14 - s**6 * sum(c[k] * q**(14 - k) for k in c))
print("f(0) =", f0, "=", float(f0))
# sanity: Bai's N=2 statement (threshold 0.72)
for N in (2, 3, 4):
    kap = N * (f0 / 2 - sp.Rational(861, 100))
    P = sp.Poly(sp.expand(R - kap * s**6 * q**14), s)
    roots = [r for r in P.intervals(eps=sp.Rational(1, 10**12)) if r[0][1] > 0]
    lo, hi = roots[0][0]
    # exact certification: no root on [0, lo] (Sturm), value at 0 positive
    nroot = P.count_roots(0, lo)
    print(f"N={N}: kappa_N = {kap} = {float(kap):.7f}; P(0) = {P.eval(0)}; "
          f"roots on [0,{float(lo):.10f}] = {nroot}; first positive root in "
          f"[{float(lo):.10f}, {float(hi):.10f}]")
    for t in (sp.Rational(72, 100), sp.Rational(6, 10)):
        print(f"   roots of P on [0,{t}] = {P.count_roots(0, t)}")
# value of V - f at a few points (float, illustration only)
for sv in (0.5, 0.6, 0.65, 0.7, 0.72):
    sv = sp.Rational(str(sv))
    val = (R / (s**6 * q**14)).subs(s, sv)
    print(f"(V-f)({sv}) = {float(val):.6f}")
