# Independent check: composition of two collinear velocities 3c/5 (units c = 1).
from fractions import Fraction as F
import sympy as sp

u = v = F(3, 5)

# 1. Einstein 1905 §5 addition theorem U = (v + w)/(1 + v w / c^2)
U = (u + v) / (1 + u * v)
print("Einstein §5:", U, float(U))

# 2. Galilean sum and clipping to c
G = u + v
print("Galilean:", G, float(G), " clipped:", min(G, 1), " error after clipping:", min(G, 1) - U, float(min(G, 1) - U))

# 3. Independent route: compose two 1+1 Lorentz boost matrices exactly
def boost(b):
    g = sp.sqrt(1 / (1 - sp.Rational(b.numerator, b.denominator) ** 2))
    b = sp.Rational(b.numerator, b.denominator)
    return sp.Matrix([[g, -g * b], [-g * b, g]])
M = sp.simplify(boost(u) * boost(v))
beta = sp.nsimplify(-M[0, 1] / M[0, 0])
print("Boost product: gamma =", M[0, 0], " beta =", beta)

# 4. Rapidity route: artanh(3/5) = ln 2, so total rapidity ln 4
r = sp.atanh(sp.Rational(3, 5))
print("artanh(3/5) =", sp.simplify(r.rewrite(sp.log)), " tanh(2*artanh(3/5)) =", sp.simplify(sp.tanh(2 * sp.log(2)).rewrite(sp.exp)))

# 5. Worldline check: object moving at w in S' (moving at v), position in S at t
g = sp.Rational(5, 4)
tp = sp.symbols("tp", positive=True)  # proper coordinate time in S'
xp = sp.Rational(3, 5) * tp
x = g * (xp + sp.Rational(3, 5) * tp)
tt = g * (tp + sp.Rational(3, 5) * xp)
print("dx/dt in S:", sp.simplify(x / tt))

# Comparison step (added after reading the record): general fraction identity and its 1/3 control
p, q, r_, s = sp.symbols("p q r s", positive=True)
num, den = p * s + r_ * q, q * s + p * r_
print("(p/q + r/s)/(1 + pr/(qs)) - num/den =", sp.simplify((p / q + r_ / s) / (1 + p * r_ / (q * s)) - num / den))
print("den - num - (q-p)(s-r) =", sp.expand(den - num - (q - p) * (s - r_)))
a = F(1, 3)
print("a = b = 1/3: Galilean", a + a, " Einstein", (a + a) / (1 + a * a))
# Exhaustive small grid: composition stays < 1 and differs from Galilean iff a, b both > 0
bad = 0
for qq in range(1, 31):
    for pp in range(qq):
        for ss in range(1, 31):
            for rr in range(ss):
                A, B = F(pp, qq), F(rr, ss)
                Uab = (A + B) / (1 + A * B)
                if not (Uab < 1) or ((Uab == A + B) != (A == 0 or B == 0)):
                    bad += 1
print("grid q,s <= 30 violations:", bad)

# Negative control: opposite directions give 0
print("Opposite directions:", (u - v) / (1 - u * v))
# Positive control: v = c, w = 3/5 must give c
print("Light + 3/5:", (1 + u) / (1 + u))
