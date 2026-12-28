"""Independent check of the premises of Galileo's odd-number law (exact rationals + mpmath)."""
from fractions import Fraction as F
import mpmath as mp


def x_const(t, v0, a):
    return v0 * t + a * t * t / 2


def segments(times, v0, a):
    xs = [x_const(t, v0, a) for t in times]
    return [xs[i + 1] - xs[i] for i in range(len(xs) - 1)]


def ratio(seg):
    return [s / seg[0] for s in seg]


# Positive control: from rest, a = 2, T = 1
print("control v0=0 a=2 T=1:", ratio(segments([F(i) for i in range(5)], F(0), F(2))))
# Positive control: from rest, arbitrary a, T
print("control v0=0 a=7/3 T=5/2:", ratio(segments([F(5, 2) * i for i in range(5)], F(0), F(7, 3))))
# (1) not from rest: v0 = 1, a = 2, T = 1
seg = segments([F(i) for i in range(5)], F(1), F(2))
print("v0=1 a=2 T=1 segments:", seg, "ratio:", ratio(seg))
# general: s2/s1 = (v0 + 3aT/2)/(v0 + aT/2) equals 3 only when v0 = 0
# (2) unequal intervals: durations 1 then 2, from rest
seg = segments([F(0), F(1), F(3)], F(0), F(2))
print("durations 1,2 from rest a=2 segments:", seg, "ratio:", ratio(seg))
# (3) linear drag dv/dt = g - k v, v(0)=0: x(t) = (g/k) (t - (1 - exp(-k t))/k)
mp.mp.dps = 40


def x_drag(t, g, k):
    return (g / k) * (t - (1 - mp.e ** (-k * t)) / k)


g, T = mp.mpf(1), mp.mpf(1)
worst = mp.mpf(0)
print("linear drag, g=1, T=1:  k, s2/s1, s2/(v_t*T)")
for kk in [mp.mpf(10) ** e for e in range(-6, 4)]:
    s1 = x_drag(T, g, kk)
    s2 = x_drag(2 * T, g, kk) - s1
    r = s2 / s1
    worst = max(worst, r)
    print("  k=%-8s s2/s1=%s s2/(vt*T)=%s" % (mp.nstr(kk, 3), mp.nstr(r, 15), mp.nstr(s2 / ((g / kk) * T), 15)))
print("max s2/s1 over scan:", mp.nstr(worst, 20), "(< 3)")
# series near k=0: s2/s1 = 3 - (4/3) k T + O(k^2)
kk = mp.mpf("1e-8")
s1 = x_drag(T, g, kk); s2 = x_drag(2 * T, g, kk) - s1
print("k=1e-8: (3 - s2/s1)/k =", mp.nstr((3 - s2 / s1) / kk, 12), "(expected 4/3)")
# g = 10, k = 1 increments over unit intervals; d1 = 10/e exactly
g, k = mp.mpf(10), mp.mpf(1)
d = [x_drag(mp.mpf(i + 1), g, k) - x_drag(mp.mpf(i), g, k) for i in range(4)]
print("g=10,k=1 increments:", [mp.nstr(y, 12) for y in d], " d1 - 10/e =", mp.nstr(d[0] - 10 / mp.e, 5))
print("  ratios:", [mp.nstr(y / d[0], 12) for y in d])
# Further cases appearing in the record
for v0 in (F(1, 10), F(1, 100)):
    print("v0=%s a=2 T=1 ratio:" % v0, [str(r) for r in ratio(segments([F(i) for i in range(5)], v0, F(2)))])
print("from rest, timing starts at t=1:", segments([F(i) for i in range(1, 6)], F(0), F(2)))
print("v0 in {0,1/8,...,2} with d2/d1 = 3:",
      [str(v) for v in (F(i, 8) for i in range(17)) if ratio(segments([F(0), F(1), F(2)], v, F(2)))[1] == 3])
print("boundaries 0,1,3,6 from rest ratio:", [str(r) for r in ratio(segments([F(0), F(1), F(3), F(6)], F(0), F(2)))])


# (4) Euler variants (L = left, R = right, T = trapezoid), from rest, a = 2, unit intervals
def euler(method, steps):
    h = F(1, steps); x = v = F(0); a = F(2); xs = [F(0)]
    for n in range(4 * steps):
        vn = v + a * h
        x += {"L": v, "R": vn, "T": (v + vn) / 2}[method] * h
        v = vn
        if (n + 1) % steps == 0:
            xs.append(x)
    return [xs[i + 1] - xs[i] for i in range(4)]


for method in "LRT":
    for steps in (1, 2, 4, 10):
        seg = euler(method, steps)
        print("Euler %s steps/interval=%d segments:" % (method, steps), [str(s) for s in seg],
              "ratio:", [str(r) for r in ratio(seg)] if seg[0] else "d1=0")
