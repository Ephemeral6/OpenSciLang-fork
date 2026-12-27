"""Rigorous check of c_max(0.050) bracket with ewald.py (ball arithmetic).

(i)  c_lo passes: P(x)-e* >= min{tau, c_lo (x-x*)^2} for all x>0.
(ii) c_hi fails: an explicit x_v with P(x_v)-e* < min{tau, c_hi (x_v-x*)^2}.
Usage: python prove.py C_LO C_HI
"""
import sys, time
sys.path.insert(0, '.')
from fractions import Fraction as Fr
from flint import arb
import ewald as E

F = E.F
lo, up = E.lower, E.upper
TAU = Fr(1, 20)
C_LO = Fr(sys.argv[1])
C_HI = Fr(sys.argv[2])
XS0 = Fr('0.66647900248777723117346317365931367780090166')  # numerical guess (Newton on midpoints)
t0 = time.time()
nev = [0]


def pt(x, x1=None, x2=None):
    nev[0] += 1
    P, A, B = E.P_series(x1 or x, x2 or x, x)
    return P.coeffs(), A.coeffs(), B.coeffs()


def ball(x1, x2):
    nev[0] += 1
    try:
        P, A, B = E.P_series(x1, x2)
    except ValueError:      # ball too wide: B's enclosure contains 0; caller bisects
        return [arb(0, 10 ** 30)] * E.NSER
    return P.coeffs()


# ---- 1. neighbourhood N of the minimiser: P''/2 >= C_LO on N (so P'' > 0) ----
NL, NR = Fr(646, 1000), Fr(676, 1000)
min_m2 = None
stack = [(NL, NR)]
nN = 0
while stack:
    a, b = stack.pop()
    m2 = lo(ball(a, b)[2])
    if m2 > -10 ** 9 and m2 >= F(C_LO):
        nN += 1
        min_m2 = m2 if min_m2 is None or m2 < min_m2 else min_m2
    else:
        assert b - a > Fr(1, 10 ** 9), ('N fails', a, b)
        mid = (a + b) / 2
        stack += [(a, mid), (mid, b)]
print('N = [%s, %s] covered by %d balls, min P\'\'/2 >= %s' % (float(NL), float(NR), nN, min_m2.str(12)))

# ---- 2. bracket of x* and e* ----
EPS = Fr(1, 10 ** 30)
xa, xb = XS0 - EPS, XS0 + EPS
pa = pt(xa)[0][1]
pb = pt(xb)[0][1]
assert up(pa) < 0 < lo(pb)
c0 = pt(XS0)[0]
e_up = up(c0[0])
e_lo = lo(c0[0] - c0[1] ** 2 / (4 * min_m2))
assert NL < xa and xb < NR
XSTAR = arb(F((xa + xb) / 2), up(F((xb - xa) / 2)))
ESTAR = arb((e_lo + e_up) / 2, up((e_up - e_lo) / 2))
print("P'(xa) <", up(pa).str(5), " P'(xb) >", lo(pb).str(5))
print('x* in', XSTAR.str(40))
print('e* in [%s, %s]' % (e_lo.str(40, radius=False), e_up.str(40, radius=False)))


# ---- 3. inner region [XL, XR] minus N: Taylor checks ----
def taylor_ok(a, b, c):
    """True if on [a,b]: P-e* >= tau  or  P-e* >= c (x-x*)^2 holds throughout."""
    m = (a + b) / 2
    w = F((b - a) / 2)
    cm = pt(m, a, b)[0]
    m2 = lo(ball(a, b)[2])
    if not (m2 > -10 ** 9):
        return False
    # tau condition: P(x) >= P(m) + P'(m) d + m2 d^2
    quad_min = lambda C0, C1, C2: lo(C0) - up(abs(C1)) * w + (min(lo(C2), arb(0)) * w * w if True else 0)
    v_tau = quad_min(cm[0] - ESTAR - F(TAU), cm[1], m2)
    if v_tau >= 0:
        return True
    dm = F(m) - XSTAR
    C0 = cm[0] - ESTAR - F(c) * dm * dm
    C1 = cm[1] - 2 * F(c) * dm
    C2 = m2 - F(c)
    v_q = quad_min(C0, C1, C2)
    return v_q >= 0


def cover(a0, b0, fn, step):
    stack = []
    x = a0
    while x < b0:
        stack.append((x, min(x + step, b0)))
        x += step
    stack.reverse()
    n = 0
    minw = b0 - a0
    while stack:
        a, b = stack.pop()
        if fn(a, b):
            n += 1
            minw = min(minw, b - a)
        else:
            assert b - a > Fr(1, 10 ** 40), ('cover fails', float(a), float(b))
            mid = (a + b) / 2
            stack += [(mid, b), (a, mid)]
    return n, minw


XL, XR = Fr(58, 100), Fr(75, 100)
n1, w1 = cover(XL, NL, lambda a, b: taylor_ok(a, b, C_LO), Fr(1, 1000))
n2, w2 = cover(NR, XR, lambda a, b: taylor_ok(a, b, C_LO), Fr(1, 1000))
print('inner [%s,%s] and [%s,%s]: %d + %d intervals, smallest widths %.3g %.3g' %
      (float(XL), float(NL), float(NR), float(XR), n1, n2, float(w1), float(w2)))


# ---- 4. outer region [1/16, XL] and [XR, 2]: monotone boxes ----
def Avals(x):
    _, A, B = pt(x)
    return A[0], B[0]


def box_ok(a, b):
    Aa, _ = Avals(a)
    _, Bb = Avals(b)
    Plow = -(F(1) * up(Aa)) ** 2 / (2 * lo(Bb))
    return lo(Plow - e_up - F(TAU)) >= 0


n3, _ = cover(Fr(1, 16), XL, box_ok, Fr(1, 100))
n4, _ = cover(XR, Fr(2), box_ok, Fr(1, 20))
print('outer boxes: %d on [1/16, %s], %d on [%s, 2]' % (n3, float(XL), n4, float(XR)))

# ---- 5. ends (0,1/16] and [2,inf) ----
d = Fr(1, 16)
A_d = Avals(d)[0]
J_small = (F(d) ** 3 * A_d) ** 2 * arb(4) ** 6 / 4    # J <= d^6 A(d)^2 / (2 * 2/4^6)
A_2 = Avals(Fr(2))[0]
J_big = A_2 ** 2 / 12                                  # J <= A(2)^2/(2*6)
print('J on (0,1/16] <=', up(J_small).str(10), '; J on [2,inf) <=', up(J_big).str(10),
      '; need J <=', lo(-e_up - F(TAU)).str(10))
assert up(J_small) < lo(-e_up - F(TAU)) and up(J_big) < lo(-e_up - F(TAU))
print('(i) PASSED for c =', C_LO)

# ---- 6. (ii) violation for C_HI ----
# right boundary x_b of {P - e* < tau}: Newton on midpoints, then step left
x = Fr('0.71705238634490017964516186563357346249')
for it in range(4):
    cc = pt(x)[0]
    f = cc[0].mid() - ESTAR.mid() - F(TAU)
    x = x - Fr((f / cc[1].mid()).str(45, radius=False).strip('[]'))
eta = Fr(1, 10 ** 16)
xv = x - eta
cv = pt(xv)[0]
gap_tau = up(cv[0] - ESTAR - F(TAU))
dv = F(xv) - XSTAR
gap_q = up(cv[0] - ESTAR - F(C_HI) * dv * dv)
print('x_v =', F(xv).str(40), ' P-e*-tau <=', gap_tau.str(5), ' P-e*-c_hi(x-x*)^2 <=', gap_q.str(5))
assert gap_tau < 0 and gap_q < 0
gv = (cv[0] - ESTAR) / (dv * dv)
print('g(x_v) = (P-e*)/(x_v-x*)^2 in', gv.str(25))
print('(ii) PASSED: c =', C_HI, 'violates at x_v')
print('evaluations', nev[0], 'time %.1f s' % (time.time() - t0))
