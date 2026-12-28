"""Secondary checks for Edelman, Fractal Fract. 2025, 9, 231 (logistic map G_K(x) = x - K x (1 - x)).
1. S_{p,4} by direct summation of Eq. (12) with kernel Eq. (6) (mpmath Levin acceleration),
   versus the printed Table 1 (alpha=0.5) and Table 2 (alpha=0.99) 'Exact Value' columns.
2. Theorem 1 with n = 2 (Eq. (24), 2x2 matrix) at alpha = 0.5, h = 1: first root of det(A) = 0
   above K_bif = 1 + sqrt(2), using the l = 2 points from Eqs. (10)-(11).
3. Iteration of Eq. (1) at K_bif2 -/+ 0.05: |x_n - x_{n-2}| at n = 4000.
"""
import math

import mpmath as mp
import numpy as np

mp.mp.dps = 30


def U(n, a):
    return mp.gamma(n + a - 1) / mp.gamma(n) if n >= 1 else mp.mpf(0)


def S(p, l, a):
    p = (p - 1) % l + 1          # Eq. (23): S_{i,l} = S_{i+l,l}
    j = p - 1
    return mp.nsum(lambda k: U(l * int(k) + j, a) - U(l * int(k) + j + 1, a), [0, mp.inf], method="levin")


table = {
    "0.5": [-1.600340512580117, 1.029969956588537, 0.347026375264616, 0.223344180726962],
    "0.99": [-0.757883584649114, 0.257180815994029, 0.251449398374527, 0.249253370280558],
}
for a, ref in table.items():
    vals = [S(p, 4, mp.mpf(a)) for p in range(1, 5)]
    print("alpha=%s S_{p,4} direct:" % a, [mp.nstr(v, 16) for v in vals],
          "max|diff vs table|=%.1e" % max(abs(float(v) - r) for v, r in zip(vals, ref)),
          "sum=%.1e" % float(sum(vals)))

a = mp.mpf("0.5")
S4 = [S(p, 4, a) for p in range(1, 5)]


def det2(K):
    C = mp.sqrt(2)
    s = (C + K - 1) / K
    d = mp.sqrt(s * (K - 1 - C) / K)
    xs = [(s - d) / 2, (s + d) / 2]
    g = [(1 - K + 2 * K * x) / mp.gamma(a) for x in xs]   # dG0/dx with h = 1
    A = mp.matrix(2, 2)
    for i in (1, 2):
        for j in (1, 2):
            A[i - 1, j - 1] = g[j - 1] * sum(S4[(m - j + 1 - 1) % 4] for m in range(i, i + 2)) + (1 if i == j else 0)
    return mp.det(A)


Kb = 1 + mp.sqrt(2)
grid = [Kb + mp.mpf("1e-6") + (mp.mpf("3.5") - Kb) * i / 400 for i in range(401)]
vals = [det2(k) for k in grid]
root = None
for i in range(400):
    if vals[i] * vals[i + 1] < 0:
        root = mp.findroot(det2, (grid[i], grid[i + 1]), solver="bisect")
        break
print("Theorem 1 n=2, alpha=0.5, h=1: first det(A)=0 root K_bif2 =", mp.nstr(root, 14))


def iterate(a, h, K, x0, N):
    Uk = np.exp([math.lgamma(k + a - 1) - math.lgamma(k) for k in range(1, N + 1)])
    c = h ** a / math.gamma(a)
    x = np.empty(N + 1); g = np.empty(N + 1)
    x[0] = x0; g[0] = c * (x0 - K * x0 * (1 - x0))
    for m in range(1, N + 1):
        x[m] = x0 - np.dot(g[:m], Uk[m - 1::-1][:m])
        g[m] = c * (x[m] - K * x[m] * (1 - x[m]))
    return x


for dK in (-0.05, 0.05):
    x = iterate(0.5, 1.0, float(root) + dK, 0.3, 4000)
    print("K=K_bif2%+.2f |x_n - x_{n-2}| at n=4000: %.3e" % (dK, abs(x[4000] - x[3998])))
