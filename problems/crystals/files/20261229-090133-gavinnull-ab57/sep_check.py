"""Independent exact check of the separation certificate in Bai, PC-90740 PROOF.md
(commit f1cbecf), section "A separation and compactness certificate".

Uses sympy exact rationals and Sturm root counting (not Bernstein bisection).
Also checks the Fourier-transform recursion T_k against direct numerical quadrature.
Run: python sep_check.py
"""
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp

c_micro = [-2320782, 127868185, -3042049079, 35697808166,
           -238556006033, 976925960513, -2552921214459,
           4328357747576, -4733988520972, 3221599236779,
           -1241074454258, 206895100741]
ks = list(range(3, 15))
c = {k: sp.Rational(v, 10**6) for k, v in zip(ks, c_micro)}

s, z = sp.symbols('s z', real=True)
q = 1 + s / 2

def nonneg_on(poly_expr, var, lo, hi):
    """Exact check that poly > 0 on [lo, hi] (hi may be oo): value at lo is positive and
    the Sturm root count on the closed interval [lo, hi] is zero."""
    P = sp.Poly(sp.expand(poly_expr), var)
    n = P.count_roots(sp.Rational(lo), None if hi is sp.oo else sp.Rational(hi))
    v0 = P.eval(sp.Rational(lo))
    pos = [(float(a), float(b), m) for (a, b), m in P.intervals(eps=sp.Rational(1, 10**8)) if b > 0]
    return (n == 0 and v0 > 0), P.degree(), (n, pos), v0
# T_k recursion
T = {2: sp.Integer(1)}
for k in range(2, 14):
    T[k + 1] = sp.expand(((2 * k - 3 + z) * T[k] - z * sp.diff(T[k], z)) / (2 * k))

# numerical check of the transform formula for k = 3, 5 at a few xi
def ft_radial(k, y, xi):
    # 3D FT of (y^2+r^2)^{-k}: 4*pi/xi * int_0^inf r sin(xi r) (y^2+r^2)^{-k} dr
    f = lambda r: r * mp.sin(xi * r) * (y * y + r * r) ** (-k)
    return 4 * mp.pi / xi * mp.quadosc(f, [0, mp.inf], omega=xi)

print("== T_k transform formula, numerical spot check (y = sqrt 2)")
mp.mp.dps = 30
y = mp.sqrt(2)
for k in (3, 5, 9):
    for xi in (0.3, 1.7, 4.0):
        lhs = ft_radial(k, y, xi)
        zz = y * xi
        rhs = mp.pi ** 2 * y ** (3 - 2 * k) * mp.e ** (-zz) * sp.lambdify(z, T[k], 'mpmath')(zz)
        print(f"k={k:2d} xi={xi:4.1f}  quad={mp.nstr(lhs, 15):>22}  formula={mp.nstr(rhs, 15):>22}  rel.diff={mp.nstr(abs(lhs/rhs-1), 3)}")

print("\n== (1) sum c_k T_k(z) >= 0 for z >= 0")
fhat = sp.expand(sum(c[k] * T[k] for k in ks))
ok, deg, inside, mn = nonneg_on(fhat, z, 0, sp.oo)
print(f"degree {deg}, value at 0 = {sp.N(fhat.subs(z, 0), 12)}, (Sturm count on [0,oo), positive roots) = {inside}, ok = {ok}")

print("\n== (2) R(s) = (1-2s^3) q^14 - s^6 sum c_k q^(14-k) >= 0 for s >= 0")
R = sp.expand((1 - 2 * s**3) * q**14 - s**6 * sum(c[k] * q**(14 - k) for k in ks))
ok2, deg2, inside2, mn2 = nonneg_on(R, s, 0, sp.oo)
print(f"degree {deg2}, (Sturm count on [0,oo), positive roots) = {inside2}, ok = {ok2}")

f0 = sum(c.values())
print(f"\nf(0) = sum c_k = {f0} = {float(f0):.6f};  f(0) - 17.22 = {float(f0 - sp.Rational(1722,100)):.6f}")

print("\n== (3) R(s) - (f(0)-17.22) s^6 q^14 >= 0 on [0, 0.72]")
R3 = sp.expand(R - (f0 - sp.Rational(1722, 100)) * s**6 * q**14)
ok3, deg3, inside3, mn3 = nonneg_on(R3, s, 0, sp.Rational(72, 100))
print(f"degree {deg3}, (Sturm count on [0,0.72], positive roots) = {inside3}, ok = {ok3}")


# margin: min over [0,0.72] of (V - f)(s) - (f(0)-17.22), sampled
Vf = lambda x: (1 - 2 * x**3) / x**6 - sum(float(c[k]) * (1 + x / 2) ** (-k) for k in ks)
import numpy as np
xs = np.linspace(1e-3, 0.72, 20001)
vals = np.array([Vf(x) for x in xs]) - float(f0 - sp.Rational(1722, 100))
print(f"sampled min over (0,0.72] of (V-f) - (f(0)-17.22): {vals.min():.6g} at s = {xs[vals.argmin()]:.5f}")
xs2 = np.linspace(1e-3, 6, 60001)
vals2 = np.array([Vf(x) for x in xs2])
print(f"sampled min over (0,6] of V - f: {vals2.min():.6g} at s = {xs2[vals2.argmin()]:.5f}")
print("\nConclusion: energy per atom >= -f(0)/2 =", float(-f0 / 2), " (two-point LP bound of this minorant)")
print("ALL OK" if (ok and ok2 and ok3) else "FAILED")
