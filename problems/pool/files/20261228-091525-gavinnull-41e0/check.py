# Independent check: equatorial null-geodesic deflection for the Teo metric
# (Jusufi & Ovgun, arXiv:1708.06725v2, eqs (1)-(3) at theta=pi/2, N=K=1, omega=2a/r^3)
# and for Kerr (Boyer-Lindquist, equator). Units G=c=1; E=1, L=b (impact parameter).
# L>0 with a>0 is prograde (co-rotating), L<0 retrograde.
from mpmath import mp, mpf, quad, sqrt, pi, findroot, ellipe, taylor, sin

mp.dps = 60

def extrap0(xs, ys):  # Lagrange interpolation of all points, evaluated at x=0
    s = 0
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        w = yi
        for j, xj in enumerate(xs):
            if j != i:
                w *= (0 - xj) / (xi - xj)
        s += w
    return s

def deflection(gtt, gtp, gpp, grr, b):
    E, L = mpf(1), mpf(b)
    def inv(r):
        D = gtt(r) * gpp(r) - gtp(r) ** 2
        return gpp(r) / D, -gtp(r) / D, gtt(r) / D  # g^tt, g^tphi, g^phiphi
    def R(r):  # g_rr * (dr/dlam)^2
        utt, utp, upp = inv(r)
        return -(utt * E ** 2 - 2 * utp * E * L + upp * L ** 2)
    def dphidlam(r):
        utt, utp, upp = inv(r)
        return -utp * E + upp * L
    r0 = findroot(R, abs(b))
    # r = r0/x, x in (0,1]; x = 1 - s^2 removes the square-root endpoint singularity
    def f(s):
        if s < mpf("1e-20"):  # integrand is finite here; dropped piece is O(1e-20)
            return mpf(0)
        x = 1 - s ** 2
        r = r0 / x
        drdx = r0 / x ** 2
        return dphidlam(r) / sqrt(R(r) / grr(r)) * drdx * 2 * s
    phi = quad(f, [0, mpf(1) / 2, 1])
    return 2 * abs(phi) - pi

def teo(b0, a, b):
    om = lambda r: 2 * a / r ** 3
    return deflection(lambda r: -(1 - r ** 2 * om(r) ** 2), lambda r: -om(r) * r ** 2,
                      lambda r: r ** 2, lambda r: 1 / (1 - b0 / r), b)

def kerr(M, a, b):
    return deflection(lambda r: -(1 - 2 * M / r), lambda r: -2 * M * a / r,
                      lambda r: r ** 2 + a ** 2 + 2 * M * a ** 2 / r,
                      lambda r: r ** 2 / (r ** 2 - 2 * M * r + a ** 2), b)

b = mpf(1)
print("1) static Teo, exact quadrature: (alpha - z)/z^2 vs z, target 3pi/16 =", mp.nstr(3 * pi / 16, 12))
zs = [mpf(k) / 2000 for k in range(1, 6)]
ys = [(teo(z, 0, b) - z) / z ** 2 for z in zs]
for z, y in zip(zs, ys):
    print("  z=%s  %s" % (mp.nstr(z, 4), mp.nstr(y, 12)))

print("  extrapolated z->0:", mp.nstr(extrap0(zs, ys), 12))

print("2) Schwarzschild: (alpha - 4m/b)/(m/b)^2, target 15pi/4 =", mp.nstr(15 * pi / 4, 12))
ms = [mpf(k) / 8000 for k in range(1, 6)]
ys = [(kerr(m, 0, b) - 4 * m) / m ** 2 for m in ms]
print("  extrapolated m->0:", mp.nstr(extrap0(ms, ys), 12))

print("3) Teo spin term, b0=0: (alpha(prograde) - alpha(retrograde))/2 / a, target -4/b^2")
for a in [mpf("1e-4"), mpf("1e-5")]:
    pro, ret = teo(0, a, b), teo(0, a, -b)
    print("  a=%s  antisym/a=%s  sym/a^2=%s" % (mp.nstr(a, 3), mp.nstr((pro - ret) / 2 / a, 12),
                                                mp.nstr((pro + ret) / 2 / a ** 2, 8)))
print("   with b0=1e-3, a=1e-5:  antisym/a =", mp.nstr((teo(mpf("1e-3"), mpf("1e-5"), b) - teo(mpf("1e-3"), mpf("1e-5"), -b)) / 2 / mpf("1e-5"), 10))

print("4) Kerr spin term: antisym/(m a), target -4/b^2")
m, a = mpf("1e-4"), mpf("1e-4")
print("  m=a=1e-4:", mp.nstr((kerr(m, a, b) - kerr(m, a, -b)) / 2 / (m * a), 10))
m, a = mpf("1e-4"), mpf("1e-5")
print("  m=1e-4,a=1e-5:", mp.nstr((kerr(m, a, b) - kerr(m, a, -b)) / 2 / (m * a), 10))

print("5) eq.(36) I1 = pi - 4 sqrt(1-z) E(pi/4 | 2z/(z-1)), Taylor in z (mpmath parameter convention)")
I1 = lambda z: pi - 4 * sqrt(1 - z) * ellipe(pi / 4, 2 * z / (z - 1))
co = taylor(I1, 0, 3)
print("  coefficients:", [mp.nstr(x, 12) for x in co], " pi/16 =", mp.nstr(pi / 16, 12))
print("  exact Teo static at z=0.1:", mp.nstr(teo(mpf("0.1"), 0, b), 12), " eq.(36):", mp.nstr(I1(mpf("0.1")), 12))

print("6) mapping b0=4m, a_T=m a_K: Teo trunc - Kerr trunc (symbolic check below)")
import sympy as sp
m_, aK, bb, b0_, aT = sp.symbols("m a_K b b0 a_T", positive=True)
for s in (1, -1):
    teo_t = b0_ / bb + s * 4 * aT / bb ** 2           # eqs (39),(56)
    kerr_t = 4 * m_ / bb + s * 4 * aK * m_ / bb ** 2  # eq (57)
    print("  sign", s, ":", sp.simplify(teo_t.subs({b0_: 4 * m_, aT: m_ * aK}) - kerr_t))
print("  static 2nd-order: 15pi/4 - (3pi/16)*16 =", sp.nsimplify(sp.Rational(15, 4) - sp.Rational(3, 16) * 16), "* pi")

print("7) record-specific values (computed after the blind pass)")
z = mpf("0.1")
print("  eq.(36) vs pi - int_0^pi sqrt(1 - z sin phi) dphi at z=0.1:",
      mp.nstr(I1(z) - (pi - quad(lambda t: sqrt(1 - z * sin(t)), [0, pi])), 5))
for y in ["1e-2", "5e-3", "2.5e-3", "1.25e-3"]:
    y = mpf(y); print("  Teo y=%s (alpha-y)/y^2=%s" % (mp.nstr(y, 4), mp.nstr((teo(y, 0, b) - y) / y ** 2, 11)))
for m in ["2.5e-3", "1.25e-3", "6.25e-4"]:
    m = mpf(m); print("  Schw m/b=%s (alpha-4m)/m^2=%s" % (mp.nstr(m, 4), mp.nstr((kerr(m, 0, b) - 4 * m) / m ** 2, 11)))
for a in ["1e-3", "5e-4", "2.5e-4"]:
    a = mpf(a); print("  Teo b0=0 a=%s (retro-pro)/(2a)=%s" % (mp.nstr(a, 3), mp.nstr((teo(0, a, -b) - teo(0, a, b)) / 2 / a, 9)))
y, at = mpf("0.008"), mpf("2e-6")
ts, ss = teo(y, 0, b), kerr(mpf("0.002"), 0, b)
print("  b0=8km,b=1000km,m=2km: Teo=%s Schw=%s diff=%s (3pi/4)(m/b)^2=%s" % (
    mp.nstr(ts, 10), mp.nstr(ss, 10), mp.nstr(ss - ts, 5), mp.nstr(3 * pi / 4 * mpf("0.002") ** 2, 5)))
print("  a_T=2km^2: Teo retro=%s pro=%s" % (mp.nstr(teo(y, at, -b), 10), mp.nstr(teo(y, at, b), 10)))
print("  Kerr m=2km,a_K=1km: retro=%s pro=%s" % (mp.nstr(kerr(mpf("0.002"), mpf("0.001"), -b), 10), mp.nstr(kerr(mpf("0.002"), mpf("0.001"), b), 10)))
print("  strong field y=0.5:", mp.nstr(teo(mpf("0.5"), 0, b), 10))
# mixed spin terms (beyond the record's checked scope): antisymmetric part = -4 a_T + c * b0 a_T + ...
a = mpf("1e-7")
xs = [mpf(k) / 4000 for k in range(1, 5)]
cs = [((teo(x, a, b) - teo(x, a, -b)) / 2 / a + 4) / x for x in xs]
print("  Teo mixed coeff of s*b0*a_T/b^3 (s=+1 prograde):", mp.nstr(extrap0(xs, cs), 9), " -pi =", mp.nstr(-pi, 9))
cs = [((kerr(x, a, b) - kerr(x, a, -b)) / 2 / (x * a) + 4) / x for x in xs]
print("  Kerr mixed coeff of s*m^2*a_K/b^3:", mp.nstr(extrap0(xs, cs), 9), " -10pi =", mp.nstr(-10 * pi, 9))