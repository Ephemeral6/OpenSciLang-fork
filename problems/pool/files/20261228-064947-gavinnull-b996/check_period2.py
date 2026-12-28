"""Independent check of the l = 2 equations (10)-(11) of Edelman, Fractal Fract. 2025, 9, 231,
for the Caputo fractional difference logistic map G_K(x) = x - K x (1 - x), 0 < alpha < 1.

Part A: symbolic solution of Eqs. (10)-(11) with l = 2, S_{1,2} = -S_{2,2} (Eq. (13)).
Part B: S_{1,2} by direct summation of Eq. (12) with kernel Eq. (6) (mpmath, alternating series),
        compared with Eq. (27) at n = 1 and with the generating function z*Gamma(a)*(1-z)^(-a) at z = -1.
Part C: residuals of Eqs. (10)-(11) at h = 2, K = 9/4, (x1, x2) = (1/3, 2/3) for several alpha.
Part D: direct iteration of Eq. (1).
"""
import math
import sys

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 30

# ---------- Part A ----------
x1, x2, K, C = sp.symbols("x1 x2 K C", real=True)
G = lambda x: x - K * x * (1 - x)
# G0 = h^a G / Gamma(a); S12 = -Gamma(a) 2^-a  =>  S12*G0 = -(h/2)^a G = -G/C,  C = (2/h)^a
eq10 = sp.Eq(x2 - x1, -(G(x1) - G(x2)) / C)       # S12 G0(x1) + S22 G0(x2), S22 = -S12
eq11 = sp.Eq(G(x1) + G(x2), 0)
sols = sp.solve([eq10, eq11], [x1, x2], dict=True)
print("Part A: all solutions of (10)-(11), l=2:")
for s in sols:
    a, b = sp.simplify(s[x1]), sp.simplify(s[x2])
    print("  x1 =", a, "; x2 =", b)
    print("     x1+x2 =", sp.factor(sp.simplify(a + b)), "; (x2-x1)^2 =", sp.factor(sp.simplify((b - a) ** 2)))
print("  at C=1 (h=2), K=9/4:")
for s in sols:
    print("    ", sp.nsimplify(s[x1].subs({C: 1, K: sp.Rational(9, 4)})),
          sp.nsimplify(s[x2].subs({C: 1, K: sp.Rational(9, 4)})))

# ---------- Part B ----------
def U(n, a):
    return mp.gamma(n + a - 1) / mp.gamma(n) if n >= 1 else mp.mpf(0)

print("\nPart B: S_{1,2} = sum_k [U(2k) - U(2k+1)]")
for a in [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9")]:
    direct = mp.nsum(lambda n: (-1) ** int(n) * U(int(n), a), [1, mp.inf], method="alternating")
    eq27 = mp.gamma(a) * mp.power(2, -a) * (-1)
    print("  alpha=%s direct=%s eq27=%s diff=%.2e" % (a, mp.nstr(direct, 18), mp.nstr(eq27, 18), float(abs(direct - eq27))))

# ---------- Part C ----------
print("\nPart C: residuals at h=2, K=9/4, x=(1/3,2/3)")
for a in [mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9")]:
    h, KK = mp.mpf(2), mp.mpf(9) / 4
    S12 = mp.nsum(lambda n: (-1) ** int(n) * U(int(n), a), [1, mp.inf], method="alternating")
    S22 = mp.nsum(lambda n: (-1) ** (int(n) + 1) * U(int(n), a), [1, mp.inf], method="alternating")  # j=1
    G0 = lambda x: h ** a * (x - KK * x * (1 - x)) / mp.gamma(a)
    X1, X2 = mp.mpf(1) / 3, mp.mpf(2) / 3
    r10 = (X2 - X1) - (S12 * G0(X1) + S22 * G0(X2))
    r11 = G0(X1) + G0(X2)
    print("  alpha=%s S12=%s S22=%s res10=%.1e res11=%.1e" % (a, mp.nstr(S12, 12), mp.nstr(S22, 12), float(abs(r10)), float(abs(r11))))
print("  Theorem 1, n=1: A_11 = G0'(x*) S_{1,2} + 1 = 0 at x*=1-1/K  ->  K = 1 + (2/h)^alpha")

# ---------- Part D ----------
def iterate(a, h, KK, x0, N):
    n = np.arange(1, N + 1)
    Uk = np.exp([math.lgamma(k + a - 1) - math.lgamma(k) for k in n])  # U(1..N)
    c = h ** a / math.gamma(a)
    x = np.empty(N + 1)
    g = np.empty(N + 1)
    x[0] = x0
    g[0] = c * (x0 - KK * x0 * (1 - x0))
    for m in range(1, N + 1):
        # x_m = x0 - sum_{k=0}^{m-1} G0(x_k) U(m-k)
        x[m] = x0 - np.dot(g[:m], Uk[m - 1::-1][:m])
        g[m] = c * (x[m] - KK * x[m] * (1 - x[m]))
    return x

print("\nPart D: iteration of Eq. (1)")
a, h = 0.5, 1.0
Kb = 1 + (2 / h) ** a
N = int(sys.argv[1]) if len(sys.argv) > 1 else 16000
for dK in (-0.01, 0.01):
    x = iterate(a, h, Kb + dK, 0.3, N)
    for m in (2000, 4000, 8000, 16000):
        if m <= N:
            print("  alpha=0.5 h=1 K=Kbif%+.2f n=%d |x_n - x_{n-1}| = %.3e  x_n=%.6f" % (dK, m, abs(x[m] - x[m - 1]), x[m]))
# control: h=2, K=9/4 (Kbif=2): does a trajectory approach {1/3, 2/3}?
for a in (0.5, 0.9):
    x = iterate(a, 2.0, 2.25, 0.3, N)
    print("  alpha=%.1f h=2 K=9/4 n=%d: x_{n-1}=%.6f x_n=%.6f" % (a, N, x[N - 1], x[N]))
