"""Checks of intermediate statements: P'' lower bounds on intervals (rigorous, ball covers) and tau table (numeric)."""
import sys
sys.path.insert(0, '.')
from fractions import Fraction as Fr
from flint import arb
import ewald as E
F, lo = E.F, E.lower


def min_P2(a0, b0, target):
    """Rigorous: cover [a0,b0] by balls with P''/2 >= target/2; return min lower bound of P''."""
    st, best, n = [(a0, b0)], None, 0
    while st:
        a, b = st.pop()
        try:
            m2 = lo(E.P_series(a, b)[0].coeffs()[2])
        except ValueError:
            m2 = arb(-10 ** 10)
        if m2 > -10 ** 9 and 2 * m2 >= F(target):
            n += 1
            best = 2 * m2 if best is None or 2 * m2 < best else best
        else:
            assert b - a > Fr(1, 10 ** 8)
            m = (a + b) / 2
            st += [(a, m), (m, b)]
    return best, n


b, n = min_P2(Fr(600, 1000), Fr(683, 1000), Fr('39.098128'))
print("[0.600,0.683]: P'' >= 39.098128 proved, %d balls, min lower bound %s" % (n, b.str(10)))
b, n = min_P2(Fr(60, 100), Fr(73, 100), Fr('30.080'))
print("[0.60,0.73]: P'' >= 30.080 proved, %d balls, min lower bound %s" % (n, b.str(10)))
for xv in ['0.683', '0.69', '0.70', '0.72', '0.73']:
    x = Fr(xv)
    print("P''(%s) = %s" % (xv, (2 * E.P_series(x, x, x)[0].coeffs()[2]).str(12)))

# numeric tau table
xs = Fr('0.66647900248777723117346317365931367780090166')
c = E.P_series(xs, xs, xs)[0].coeffs()
es = c[0].mid()


def Pc(x):
    return [v.mid() for v in E.P_series(x, x, x)[0].coeffs()]


def fr(a):
    return Fr(a.str(45, radius=False).strip('[]'))


for tau in ['0.001', '0.01', '0.03', '0.05']:
    T = F(Fr(tau))
    row = [tau]
    for side in (-1, 1):
        x = xs + side * Fr(tau) ** 0.5 * Fr(2, 9) * 1
        x = xs + side * Fr(str(float(Fr(tau)) ** 0.5 / 4.5))
        for it in range(30):
            cc = Pc(x)
            x = x - fr((cc[0] - es - T) / cc[1])
        d = F(x - xs)
        row += [F(x).str(8, radius=False), (T / (d * d)).str(8, radius=False)]
    print('tau=%s  left x=%s ratio=%s  right x=%s ratio=%s' % tuple(row))
