"""Rigorous lower bound for Bai's single-step majorant B at one feasible point of the
region of cover6_wide.py, (a,b,c,s,t,h) = (0.91, 2, 2.91, 0.5, 0.5, 0.54) (exact decimals).
B = P0 + P1 + S+(2h) + sum_{n>=3} S(nh) as in b_sup_wide.py.  Every term of B is positive
here (all arguments of w are >= 0.91 > 2^(-1/3); w+(x) - w(x) = (1-R)x^-6 =
exp(-y)(1+y+y^2/2+3y^3/20+y^4/40)x^-6 > 0 with y = 120^(1/3) x), so the partial sum over
|i|,|j| <= K, 3 <= n <= NMAX, with w+ kept only at (i,j) = (0,0) and replaced by w
elsewhere, is a lower bound.  mpmath interval arithmetic.
Usage: python b_lower_point.py [K] [NMAX]
"""
import sys
from mpmath import iv, mpf

iv.prec = 100
K = int(sys.argv[1]) if len(sys.argv) > 1 else 16
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 16
a, b, c = iv.mpf('0.91'), iv.mpf(2), iv.mpf('2.91')
s, t, h = iv.mpf('0.5'), iv.mpf('0.5'), iv.mpf('0.54')
m = (a + b - c) / 2


def w(x):
    return 2 / x ** 3 - 1 / x ** 6


def q(i, j):
    return a * i * i + b * j * j + 2 * m * i * j


P0 = P1 = Sp = far = iv.mpf(0)
mind = None
for i in range(-K, K + 1):
    for j in range(-K, K + 1):
        qq = q(i, j)
        if (i, j) != (0, 0):
            P0 += w(qq) / 2
            mind = qq if mind is None else iv.mpf(min(mind.a, qq.a))
        qp = a * (s - i) ** 2 + b * (t - j) ** 2 + 2 * m * (s - i) * (t - j) + h * h
        mind = iv.mpf(min(mind.a, qp.a)) if mind is not None else qp
        P1 += w(qp)
        x = qq + 4 * h * h
        if (i, j) == (0, 0):
            y = iv.mpf(120) ** (iv.mpf(1) / 3) * x
            Sp += w(x) + iv.exp(-y) * (1 + y + y ** 2 / 2 + 3 * y ** 3 / 20 + y ** 4 / 40) / x ** 6
        else:
            Sp += w(x)
        for n in range(3, NMAX + 1):
            far += 2 / (qq + (n * h) ** 2) ** 3
tot = P0 + P1 + Sp + far
print(f"K={K} NMAX={NMAX}  min squared distance among enumerated (lower end) = {mpf(mind.a)}")
print(f"P0 >= {mpf(P0.a)}\nP1 >= {mpf(P1.a)}\nS+ >= {mpf(Sp.a)}\nfar >= {mpf(far.a)}")
print(f"B >= {mpf(tot.a)}")
