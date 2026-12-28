"""Independent arithmetic check for legacy-09c6683c66eb.

Inputs (Moradi et al., Polymers 2021, 13, 286, Section 3.3 and Table 1), W/(m K):
  a = 6.86  S5 densified (cured and cooled under 2.0 MPa)
  b = 5.44  S5 after reheating above Tg and cooling without pressure
  c = 6.76  S5 after reheating above Tg and cooling under 2.0 MPa
  s4 = 7.67 S4, the other 2.0 MPa specimen (Table 1)
"""
from fractions import Fraction as F
from itertools import product

a, b, c, s4 = F("6.86"), F("5.44"), F("6.76"), F("7.67")


def rec(a, b, c):
    return (c - b) / (a - b)


r = rec(a, b, c)
print("recovery S5 = %s = %.4f%%" % (r, 100 * float(r)))
print("alt baseline S4: (c-b)/(s4-b) = %s = %.4f%%" % (rec(s4, b, c), 100 * float(rec(s4, b, c))))
print("drop a-b = %s, regain c-b = %s" % (a - b, c - b))

for d in (F("0.020"), F("0.021"), F("0.022"), F("0.05"), F("0.1")):
    worst = min(rec(a + sa * d, b + sb * d, c + sc * d)
                for sa, sb, sc in product((-1, 1), repeat=3))
    print("delta=%s worst-case recovery = %.5f (>=0.9: %s)" % (d, float(worst), worst >= F(9, 10)))

# largest delta keeping worst case >= 0.9: worst vertex is (a+d, b+d, c-d),
# giving (c-b-2d)/(a-b) >= 9/10  ->  d <= (c-b - 9/10 (a-b))/2
dmax = (c - b - F(9, 10) * (a - b)) / 2
print("max delta for >=90%% = %s W/(m K)" % dmax)
# C/A ratio and differences against the two printed S1 values (Table 1: 3.34, Sec. 3.3: 3.44)
print("C/A = %s = %.4f%%" % (c / a, 100 * float(c / a)))
print("C - S1 =", [float(c - s1) for s1 in (F("3.34"), F("3.44"))])
# record's hypothetical slab: q = k*dT/L, dT = 1 K; A at 2 mm vs S1 at 1 mm, W/m^2
q = lambda k, mm: k * 1 / (F(mm) / 1000)
for s1 in (F("3.34"), F("3.44")):
    print("S1=%s: q(A,2mm)-q(S1,1mm) = %s; with +-0.005 rounding: [%s, %s]" % (
        s1, q(a, 2) - q(s1, 1), q(a - F("0.005"), 2) - q(s1 + F("0.005"), 1),
        q(a + F("0.005"), 2) - q(s1 - F("0.005"), 1)))
# negative control: a reading set with no recovery must give 0
print("control rec(a,b,b) =", rec(a, b, b), "; control rec(a,b,a) =", rec(a, b, a))
