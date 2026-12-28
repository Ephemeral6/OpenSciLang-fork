# Independent re-check of legacy-53fa449cd8ce (velocities in units of c).
# Needs sympy and mpmath. Run: python -I verify.py
from fractions import Fraction as F
import sympy as sp
import mpmath as mp

R = sp.Rational
D = lambda a: (1 + a) / (1 - a)
add = lambda a, b: (a + b) / (1 + a * b)
inv = lambda d: (d - 1) / (d + 1)

# 1) multiplicative representation of collinear addition
u, v = sp.symbols('u v', real=True)
print("1) simplify(D(u+v) - D(u)D(v)) =", sp.simplify(D(add(u, v)) - D(u) * D(v)))
x, y, z = R(1, 2), R(1, 3), R(1, 4)
print("   (1/2+1/3)+1/4 =", add(add(x, y), z), " 1/2+(1/3+1/4) =", add(x, add(y, z)),
      " D product =", D(x) * D(y) * D(z), "->", inv(D(x) * D(y) * D(z)), " classical sum =", x + y + z)

# 2) separation derivative, closing rate, relative velocity; 3) same speed
vP, vQ = R(3, 5), R(-3, 5)
print("2) D(vP), D(vQ) =", D(vP), D(vQ), " d(xQ-xP)/dt =", vQ - vP, " closing rate =", vP - vQ)
print("   velocity of Q in P frame =", (vQ - vP) / (1 - vP * vQ), " via D:", inv(D(vQ) / D(vP)))
w = R(3, 5)
print("3) same direction, same speed: closing rate =", w - w)

# 4) non-collinear composition: s measured in a frame moving with u (no rotation)
def ein(u_, s_):
    u_ = sp.Matrix(u_); s_ = sp.Matrix(s_)
    g = 1 / sp.sqrt(1 - u_.dot(u_)); us = u_.dot(s_)
    return sp.simplify((u_ + s_ / g + g / (1 + g) * us * u_) / (1 + us))
n2 = lambda r: sp.nsimplify(r.dot(r))
r1 = ein([R(3, 5), 0], [0, R(5, 13)]); r2 = ein([0, R(5, 13)], [R(3, 5), 0])
print("4) order 1:", list(r1), n2(r1), " order 2:", list(r2), n2(r2),
      " classical |U|^2 =", R(3, 5) ** 2 + R(5, 13) ** 2)
cr = r1[0] * r2[1] - r1[1] * r2[0]
print("   cross =", cr, " angle (deg) =", sp.N(sp.atan2(cr, r1.dot(r2)) * 180 / sp.pi, 8))
p, q, s = [R(3, 5), 0], [0, R(3, 5)], [0, R(-3, 5)]
L = ein(list(ein(p, q)), s); Rr = ein(p, list(ein(q, s)))
print("   (p+q)+s =", list(L), n2(L), "  p+(q+s) =", list(Rr), n2(Rr))

# 5) Einstein 1905 sec. 5 magnitude formula: cos vs sin in the denominator, against direct composition
#    ("direct" = ein() above; for a frame moving along x it reduces to the sec. 5 x and y formulas)
mp.mp.dps = 30
vv = mp.mpf(3) / 5  # frame velocity along x, as in sec. 5
for ww, al in [(mp.mpf(3) / 5, mp.pi / 2), (mp.mpf(1) / 2, mp.pi / 3), (mp.mpf(1) / 2, mp.pi / 6)]:
    num = mp.sqrt(vv ** 2 + ww ** 2 + 2 * vv * ww * mp.cos(al) - (vv * ww * mp.sin(al)) ** 2)
    pt = ein([R(3, 5), 0], [sp.Float(str(ww * mp.cos(al)), 30), sp.Float(str(ww * mp.sin(al)), 30)])
    print("5) v=%s w=%s alpha=%s deg: direct=%s cos-form=%s sin-form=%s" % (
        mp.nstr(vv, 3), mp.nstr(ww, 3), mp.nstr(al * 180 / mp.pi, 4), sp.N(sp.sqrt(pt.dot(pt)), 15),
        mp.nstr(num / (1 + vv * ww * mp.cos(al)), 15), mp.nstr(num / (1 + vv * ww * mp.sin(al)), 15)))

# Scan below re-runs the original record's own scan (its values, angles and formula), not an independent design.
vals = sorted({F(a, b) for b in range(2, 13) for a in range(1, b)})
angs = [(F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5)), (F(-3, 5), F(4, 5)), (F(-1), F(0))]
def U2(a, b, c, sn, use_sin):
    den = 1 + a * b * (sn if use_sin else c)
    return (a * a + b * b + 2 * a * b * c - (a * b * sn) ** 2) / den ** 2
for use_sin in (False, True):
    per = [sum(U2(a, b, c, sn, use_sin) >= 1 for a in vals for b in vals) for c, sn in angs]
    print("   scan", len(vals), "values,", "sin" if use_sin else "cos", "denominator:",
          len(vals) ** 2 * 5, "inputs,", sum(per), "with |U|>=1", per)
print("   worst (sin):", max((U2(a, b, c, sn, True), a, b, c) for a in vals for b in vals for c, sn in angs))
print("   ordered pairs with a+b>=1:", sum(a + b >= 1 for a in vals for b in vals))
print("   alpha=0, a=b=3/5: cos", U2(F(3, 5), F(3, 5), 1, 0, False), " sin", U2(F(3, 5), F(3, 5), 1, 0, True))
