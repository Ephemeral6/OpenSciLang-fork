"""Independent recomputation of horizon positions in Nagasaki, PRD 100, 066032 (2019).

Eq. (6):  f(r) = 1 + r^2 - r_m^2 / r^2            -> horizon: r^4 + r^2 - r_m^2 = 0
Eq. (28): Delta_ra = (r^2 + a^2)(r^2 + 1) - 2m     -> horizon: largest root
z = 1/r.  Three routes per case: (A) bisection on g(z) = z^2 f(z) in z,
(B) mpmath.polyroots of the quartic in r, (C) the paper's closed forms (22), (29).
Then compare the printed values with round-half-up and truncation.
Usage: python zh_check.py   (needs mpmath; runs in < 1 s)
"""
import mpmath as mp

mp.mp.dps = 50


def bisect(g, lo, hi, n=400):
    glo = g(lo)
    for _ in range(n):
        mid = (lo + hi) / 2
        if (g(mid) > 0) == (glo > 0):
            lo, glo = mid, g(mid)
        else:
            hi = mid
    return (lo + hi) / 2


def zh_schw(rm):
    rm = mp.mpf(rm)
    # (A) in z: z^2 f(z) = 1 + z^2 - rm^2 z^4, positive at z=0, negative at large z
    A = bisect(lambda z: 1 + z**2 - rm**2 * z**4, mp.mpf(0), mp.mpf(10))
    # (B) quartic in r: r^4 + 0 r^3 + r^2 + 0 r - rm^2
    roots = mp.polyroots([1, 0, 1, 0, -rm**2], maxsteps=200, extraprec=200)
    B = 1 / max(mp.re(x) for x in roots if abs(mp.im(x)) < mp.mpf(10) ** -30)
    # (C) eq. (22)
    C = mp.sqrt((1 + mp.sqrt(1 + 4 * rm**2)) / (2 * rm**2))
    return A, B, C


def zh_kerr(m, a, eq29=True):
    m, a = mp.mpf(m), mp.mpf(a)
    A = bisect(lambda z: (1 + a**2 * z**2) * (1 + z**2) - 2 * m * z**4, mp.mpf(0), mp.mpf(10))
    # Delta_ra = r^4 + (1+a^2) r^2 + a^2 - 2m
    roots = mp.polyroots([1, 0, 1 + a**2, 0, a**2 - 2 * m], maxsteps=200, extraprec=200)
    B = 1 / max(mp.re(x) for x in roots if abs(mp.im(x)) < mp.mpf(10) ** -30)
    k = 8 if eq29 else 4  # k=4 is a deliberately corrupted eq. (29) (negative control)
    C = mp.sqrt((1 + a**2 + mp.sqrt((1 + a**2) ** 2 + k * m - 4 * a**2)) / (4 * m - 2 * a**2))
    return A, B, C


def rnd(x, d):  # round half up
    q = mp.mpf(10) ** d
    return mp.floor(x * q + mp.mpf("0.5")) / q


def trunc(x, d):
    q = mp.mpf(10) ** d
    return mp.floor(x * q) / q


def verdict(x, printed, d):
    p = mp.mpf(printed)
    r, t = rnd(x, d), trunc(x, d)
    return "round=%s %s | trunc=%s %s" % (
        mp.nstr(r, d + 1), "OK" if abs(r - p) < 1e-12 else "NO",
        mp.nstr(t, d + 1), "OK" if abs(t - p) < 1e-12 else "NO")


print("== Schwarzschild-AdS, eq. (6)/(22) ==")
vals = {}
for rm in [10, 30, 50, 70, 90]:
    A, B, C = zh_schw(rm)
    vals[rm] = C
    print("r_m=%-3d z_h=%s  |A-C|=%s |B-C|=%s  f(r_h)=%s  r_m^-1/2=%s" % (
        rm, mp.nstr(C, 15), mp.nstr(abs(A - C), 3), mp.nstr(abs(B - C), 3),
        mp.nstr(1 + (1 / C) ** 2 - rm**2 * C**2, 3), mp.nstr(mp.mpf(rm) ** -0.5, 6)))

print("\n== Kerr-AdS, eq. (28)/(29), m = 1e5 ==")
kv = {}
for a in ["0", "0.01", "0.02", "0.03", "0.04", "0.05"]:
    A, B, C = zh_kerr(100000, a)
    kv[a] = C
    print("a=%-5s z_h=%s  |A-C|=%s |B-C|=%s" % (a, mp.nstr(C, 15), mp.nstr(abs(A - C), 3), mp.nstr(abs(B - C), 3)))
print("z_h(a=0.05)-z_h(a=0) = %s" % mp.nstr(kv["0.05"] - kv["0"], 4))
print("consistency: Kerr a=0, m=1e5 vs Schw r_m^2=2e5: diff = %s" % mp.nstr(kv["0"] - zh_schw(mp.sqrt(200000))[2], 3))

print("\n== printed values vs rounding rules ==")
cases = [("PRD/v2 p.5  r_m=10", vals[10], "0.324", 3),
         ("PRD/v2 p.5  r_m=90", vals[90], "0.105", 3),
         ("arXiv v1 p.5 r_m=10", vals[10], "0.32", 2),
         ("arXiv v1 p.5 r_m=90", vals[90], "0.10", 2),
         ("PRD p.9 a=0    m=1e5", kv["0"], "0.047", 3),
         ("PRD p.9 a=0.05 m=1e5", kv["0.05"], "0.047", 3)]
for name, x, p, d in cases:
    print("%-22s exact=%s printed=%-6s %s" % (name, mp.nstr(x, 8), p, verdict(x, p, d)))

print("\n== alternative readings (controls) ==")
for rm in [10, 90]:
    ap = mp.mpf(rm) ** -0.5
    print("large-mass approx r_m^-1/2, r_m=%d: %s -> 3dp round %s / trunc %s" % (
        rm, mp.nstr(ap, 8), mp.nstr(rnd(ap, 3), 3), mp.nstr(trunc(ap, 3), 3)))
print("misread f = 1+r^2-r_m/r^2 (r_m=90): z_h=%s" % mp.nstr(zh_schw(mp.sqrt(90))[2], 6))
print("misread m=105 (a=0): z_h=%s" % mp.nstr(zh_kerr(105, 0)[2], 6))
A, B, C = zh_kerr(100000, "0.05", eq29=False)
print("corrupted eq.(29) 8m->4m (a=0.05): closed=%s root=%s diff=%s" % (mp.nstr(C, 6), mp.nstr(B, 6), mp.nstr(C - B, 3)))

print("\n== eq. (7) prefactor vs Witten (1998) eq. (2.7), n=4 ==")
volS3 = 2 * mp.pi**2
print("paper  16*pi/(5*Vol S3) = %s = 8/(5 pi) = %s" % (mp.nstr(16 * mp.pi / (5 * volS3), 10), mp.nstr(8 / (5 * mp.pi), 10)))
print("Witten 16*pi/(3*Vol S3) = %s = 8/(3 pi) = %s ; ratio paper/Witten = %s" % (
    mp.nstr(16 * mp.pi / (3 * volS3), 10), mp.nstr(8 / (3 * mp.pi), 10), mp.nstr(mp.mpf(3) / 5, 4)))
