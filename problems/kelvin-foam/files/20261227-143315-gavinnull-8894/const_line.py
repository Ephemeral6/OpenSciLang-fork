# Independent recomputation of the theorem constants and the Corollary 2 line control.
# Constants, optima, zero, slope and crossing: ordinary 40-digit mpmath floats (findroot/diff).
# Interval arithmetic (mpmath.iv, outward rounding) only for: the c=1/2 constant enclosure, T(n),
# the n=271 bisection certificate and the n=272 violation at S=60.
import sys
import mpmath as mp
from mpmath import iv

mp.mp.dps = 40
iv.dps = 40

s0 = mp.cbrt(36 * mp.pi)

def dome(c):      # bound from the c*G(d) dome: s0 (1 + c pi/12)^(2/3) / (1 + c^2/6)
    return s0 * (1 + c * mp.pi / 12) ** (mp.mpf(2) / 3) / (1 + c ** 2 / 6)

def tent(c):      # bound from the tent dome c*d: s0 (1 + c pi/8)^(2/3) / sqrt(1 + c^2)
    return s0 * (1 + c * mp.pi / 8) ** (mp.mpf(2) / 3) / mp.sqrt(1 + c ** 2)

print("s0 =", mp.nstr(s0, 20))
print("dome c=1/2 :", mp.nstr(dome(mp.mpf(1) / 2), 25))
copt = mp.findroot(lambda c: mp.diff(dome, c), 0.48)
print("dome c_opt :", mp.nstr(copt, 12), mp.nstr(dome(copt), 12))
print("tent c=1/4 :", mp.nstr(tent(mp.mpf(1) / 4), 12))
topt = mp.findroot(lambda c: mp.diff(tent, c), 0.25)
print("tent c_opt :", mp.nstr(topt, 12), mp.nstr(tent(topt), 12))

# interval enclosure of the c=1/2 constant
s0i = (36 * iv.pi) ** (iv.mpf(1) / 3)
half = iv.mpf(1) / 2
encl = s0i * (1 + half * iv.pi / 12) ** (iv.mpf(2) / 3) / (1 + half ** 2 / 6)
print("dome c=1/2 interval:", encl)

# Corollary 2: D <= (2/3) f(S), f(S) = S^2 (1 - k/(u-1)), u = (S/b)^(3/2), b = s0*24/25, k = pi/24
b = s0 * 24 / 25
k = mp.pi / 24
def f(S):
    u = (S / b) ** mp.mpf(1.5)
    return S ** 2 * (1 - k / (u - 1))
z = b * (1 + k) ** (mp.mpf(2) / 3)
print("zero of f  :", mp.nstr(z, 25))
print("f'(z)      :", mp.nstr(mp.diff(f, z), 12))
print("f(5.0393)  :", mp.nstr(f(mp.mpf('5.0393')), 12))

slope = mp.mpf('65.3'); s_star = mp.mpf('5.0393')
g = lambda S: slope * (S - s_star) - f(S)
# stationary point of the gap g = line - f (it is a maximum) and the far crossing
Smin = mp.findroot(lambda S: mp.diff(g, S), 6)
print("stationary point (maximum) of line-f at S =", mp.nstr(mp.re(Smin), 10), "gap", mp.nstr(mp.re(g(Smin)), 10))
cross = mp.findroot(g, 60)
print("far crossing line=f at S =", mp.nstr(cross, 12))

bi = iv.mpf(s0i) * 24 / 25
ki = iv.pi / 24
slope_i = iv.mpf('65.3'); s_star_i = iv.mpf('5.0393')

def fI(X):   # natural interval extension, and a monotone bound; return the tighter upper bound
    u = (X / bi) ** iv.mpf(1.5)
    nat = X ** 2 * (1 - ki / (u - 1))
    lo = iv.mpf(X.a); hi = iv.mpf(X.b)
    uh = (hi / bi) ** iv.mpf(1.5)
    mono = hi ** 2 - ki * lo ** 2 / (uh - 1)
    return nat.b if nat.b < mono.b else mono.b

def check(T):
    stack = [(mp.make_mpf(s0i._mpi_[0]), mp.mpf(T))]   # start at the lower end of the s0 enclosure
    boxes = 0; fails = []
    while stack:
        a, c = stack.pop()
        X = iv.mpf([a, c])
        up = fI(X)
        linelo = (slope_i * (iv.mpf(a) - s_star_i)).a
        if up < linelo:
            boxes += 1
            continue
        if c - a < mp.mpf('1e-9'):
            fails.append((a, c))
            break   # stop at the first box that cannot be certified
        m = (a + c) / 2
        stack.append((m, c)); stack.append((a, m))
    return boxes, fails

for n in (271, 272):
    Ti = n * s_star_i - (n - 1) * s0i
    T = mp.make_mpf(Ti._mpi_[1])   # upper end of the interval enclosure of T(n)
    boxes, fails = check(T)
    msg = f"n={n}: T={mp.nstr(T, 12)} (upper end of enclosure) boxes_passed={boxes} failed_boxes={len(fails)}"
    if fails:
        a, c = fails[0]
        # floating-point (40-digit) values only; this box is NOT a certified violation
        msg += (f"\n  first unresolved box [{mp.nstr(a, 16)}, {mp.nstr(c, 16)}] (width < 1e-9, not certified either way);"
                f" float f-line at its ends: {mp.nstr(-g(a), 6)}, {mp.nstr(-g(c), 6)}")
    print(msg)

# interval-certified violation for n = 272 at S = 60 (60 lies below the lower end of the T(272) enclosure)
T272 = 272 * s_star_i - 271 * s0i
X = iv.mpf(60)
uX = (X / bi) ** iv.mpf(1.5)
fX = X ** 2 * (1 - ki / (uX - 1))
lineX = slope_i * (X - s_star_i)
print("n=272 check at S=60: T(272) lower end =", mp.nstr(mp.make_mpf(T272._mpi_[0]), 12),
      "| f(60) in", fX, "| line(60) in", lineX,
      "| certified f > line:", bool(fX.a > lineX.b), "| f-line ~", mp.nstr(-g(mp.mpf(60)), 10))
