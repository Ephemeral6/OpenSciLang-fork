# Independent check of Q(t) = int_{-a}^{a} g_beta(t,x) dx, Ascione (2022), eqs. (16), (31), Remark 4.
# alpha = 1/2, beta = 2, a = 1.  g = sum_n F_n(t) x^{2n}/(2n)!,  F_n = D^{n/2} f,  f(t) = exp(-t^-2).
# Even n: F_n = f^{(n/2)} (exact sympy derivative).
# Odd n = 2m-1, two routes:
#   A: F_n = d^m/dt^m H(t), H = I^{1/2} f, by high-precision numerical differentiation (mp.diff)
#   B: F_n = I^{1/2}[f^{(m)}](t)
# I^{1/2} g(t) = (1/sqrt(pi)) int_0^t (t-s)^{-1/2} g(s) ds = (2/sqrt(pi)) int_0^{sqrt t} g(t-u^2) du.
import sys
from functools import lru_cache
import sympy as sp
import mpmath as mp

mp.mp.dps = 30
T = sp.symbols('t', positive=True)
f = sp.exp(-T**-2)
MAXM = 12
DER = [sp.lambdify(T, sp.diff(f, T, m), 'mpmath') for m in range(MAXM + 1)]

def fd(m, t):
    t = mp.mpf(t)
    return mp.mpf(0) if t <= 0 else DER[m](t)

def I_half(g, t):
    t = mp.mpf(t)
    if t <= 0:
        return mp.mpf(0)
    r = mp.sqrt(t)
    return 2 / mp.sqrt(mp.pi) * mp.quad(lambda u: g(t - u * u), [0, r / 2, r])

def H(t):
    return I_half(lambda s: fd(0, s), t)

def F_A(n, t):
    if n % 2 == 0:
        return fd(n // 2, t)
    m = (n + 1) // 2
    with mp.workdps(50):
        return mp.diff(H, mp.mpf(t), m)

@lru_cache(maxsize=None)
def F_B(n, ts):
    t = mp.mpf(ts)
    if n % 2 == 0:
        return fd(n // 2, t)
    m = (n + 1) // 2
    return I_half(lambda s: fd(m, s), t)

def Q(ts, N, F, a=1):
    a = mp.mpf(a)
    return sum(F(n, ts) * 2 * a ** (2 * n + 1) / mp.factorial(2 * n + 1) for n in range(N + 1))

def J(ts, N, F, a=1):
    a = mp.mpf(a)
    return sum(F(n, ts) * 2 * a ** (2 * n - 1) / mp.factorial(2 * n - 1) for n in range(1, N + 1))

def P(*x):
    print(*x)
    sys.stdout.flush()

t0 = '0.6'
P('F_n at t=0.6: route A (numerical d^m of I^1/2 f) vs route B (I^1/2 of f^(m))')
for n in range(0, 10):
    a_, b_ = F_A(n, t0), F_B(n, t0)
    P(' n=%2d  A=%s  B=%s  |A-B|=%s' % (n, mp.nstr(a_, 16), mp.nstr(b_, 16), mp.nstr(abs(a_ - b_), 3)))

P('Q_N(0.6), a=1, route A (N<=9) and route B:')
for N in (2, 4, 6, 8, 9):
    P(' N=%2d  QA=%s  QB=%s' % (N, mp.nstr(Q(t0, N, F_A), 18), mp.nstr(Q(t0, N, F_B), 18)))
for N in (10, 12, 16, 20, 23):
    P(' N=%2d  QB=%s   last term=%s' % (N, mp.nstr(Q(t0, N, F_B), 18),
      mp.nstr(F_B(N, t0) * 2 / mp.factorial(2 * N + 1), 3)))

for ts in ('0.3', '0.6', '1.0'):
    P('t=%s  Q_23=%s  J_23=%s  g(t,0)=%s' % (ts, mp.nstr(Q(ts, 23, F_B), 14), mp.nstr(J(ts, 23, F_B), 14), mp.nstr(fd(0, ts), 14)))

# semigroup control I^{1/2} F_n = F_{n-1} (Proposition 1), and balance Q = I^{1/2}[J]
mp.mp.dps = 20
for n in (1, 2, 3, 4):
    lhs = I_half(lambda s: F_B(n, mp.nstr(s, 25)) if s > 0 else mp.mpf(0), t0)
    P('semigroup n=%d  I^1/2 F_n=%s  F_{n-1}=%s' % (n, mp.nstr(lhs, 14), mp.nstr(F_B(n - 1, t0), 14)))
Jfun = lambda s: J(mp.nstr(s, 25), 10, F_B) if s > 0 else mp.mpf(0)
IJ = I_half(Jfun, t0)
I1J = mp.quad(Jfun, [0, mp.mpf('0.3'), mp.mpf(t0)])
P('balance: Q_9(0.6)=%s  I^1/2[J_10](0.6)=%s  ordinary int_0^t J_10=%s (negative control)' % (
    mp.nstr(Q(t0, 9, F_B), 14), mp.nstr(IJ, 14), mp.nstr(I1J, 14)))
