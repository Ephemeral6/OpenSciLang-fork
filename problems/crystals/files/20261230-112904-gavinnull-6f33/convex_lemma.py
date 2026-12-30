# Exact checks (sympy) for the convexity / majorization lemmas used with N steps.
#  (a) the two Laplace integrals behind the convexity of S_+ and S
#  (b) the quantitative majorization identity for n = 2 with N steps:
#      4|D|^2 - sum_i (D_i + D_{i+1})^2 = sum_i (D_i - D_{i+1})^2   (cyclic)
#      and for N = 3 with sum D = 0 this equals 3 sum D_i^2
#  (c) the window matrices c_j(i,n)/n are doubly stochastic (N = 3, n <= 12)
import sympy as sp

t, s = sp.symbols('t s', positive=True)
g = t**2 - t**5 / 120
I1 = sp.simplify(sp.integrate(g * (2 * s * t - 1) * sp.exp(-s * t), (t, 0, sp.oo)))
I2 = sp.simplify(sp.integrate(t**2 * (2 * s * t - 1) * sp.exp(-s * t), (t, 0, sp.oo)))
print("(a) int_0^oo (t^2 - t^5/120)(2st-1)e^{-st} dt =", I1, "  [positive iff s^3 > 11/10]")
print("    int_0^oo t^2 (2st-1) e^{-st} dt =", I2)
print("    threshold L = (11/10)^(1/6) =", sp.N(sp.Rational(11, 10) ** sp.Rational(1, 6), 15),
      "; half of it (gap) =", sp.N(sp.Rational(11, 10) ** sp.Rational(1, 6) / 2, 15))
# the integrand of S_+ uses w_+ = int_0^T g e^{-xt}, T = 120^(1/3): g >= 0 on [0,T], g < 0 beyond
T = sp.Rational(120) ** sp.Rational(1, 3)
print("    g(T) =", sp.simplify(g.subs(t, T)), "; w(x) =", sp.simplify(sp.integrate(g * sp.exp(-s * t), (t, 0, sp.oo))))

for N in (2, 3, 4, 5):
    D = sp.symbols('D0:%d' % N)
    lhs = sum(4 * D[i] ** 2 - (D[i] + D[(i + 1) % N]) ** 2 for i in range(N))
    rhs = sum((D[i] - D[(i + 1) % N]) ** 2 for i in range(N))
    print("(b) N=%d: 4|D|^2 - sum (D_i+D_{i+1})^2 - sum (D_i-D_{i+1})^2 =" % N, sp.expand(lhs - rhs))
D0, D1 = sp.symbols('D0 D1')
D2 = -D0 - D1
e3 = sp.expand((D0 - D1) ** 2 + (D1 - D2) ** 2 + (D2 - D0) ** 2 - 3 * (D0 ** 2 + D1 ** 2 + D2 ** 2))
print("    N=3, sum D = 0: sum (D_i - D_{i+1})^2 - 3 sum D_i^2 =", e3)

ok = True
for n in range(1, 13):
    Mx = [[sp.Rational(sum(1 for q in range(n) if (i + q) % 3 == j), n) for j in range(3)] for i in range(3)]
    rows = all(sum(r) == 1 for r in Mx); cols = all(sum(Mx[i][j] for i in range(3)) == 1 for j in range(3))
    ok = ok and rows and cols
print("(c) window matrices c_j(i,n)/n doubly stochastic for N=3, n=1..12:", ok)
