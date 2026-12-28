"""Sign of B(0.96,l) at the two 100-digit endpoints of lj-stacking-threshold precision.md, at 150 digits."""
import mpmath as mp
import lj

mp.mp.dps = 150
lj_cut = 360  # e^-360 << 1e-150


def parts(p, a, z):
    A = mp.sqrt(3) / 2 * a * a
    G0 = 4 * mp.pi / (mp.sqrt(3) * a)
    pref = 2 * mp.pi / mp.factorial(p - 1)
    s_d = mp.mpf(0)
    for Q, t, d in lj.SHELLS:
        g = G0 * mp.sqrt(Q)
        if g * z > lj_cut:
            return mp.mpf(3) / 2 * s_d / A
        if d:
            s_d += d * pref * (g / (2 * z)) ** (p - 1) * mp.besselk(p - 1, g * z)
    raise ValueError('shells too short')


def G(a, z):
    return 2 * parts(3, a, z) - parts(6, a, z)


def B(a, l):
    s = mp.mpf(0); k = 2
    while True:
        c = (1 if k % 2 == 0 else 0) - (1 if k % 3 == 0 else 0)
        if c:
            g = G(a, k * l)
            s += c * g
            if abs(g) < mp.mpf(10) ** -145:
                return s
        k += 1


a = mp.mpf('0.96')
base = '0.56180723305425144792203711046115495320691454144031404229409859477052922026526161961167854255057575'
for last in ('64', '65'):
    l = mp.mpf(base + last)
    b = B(a, l)
    print('l = ...' + last, ' 1e112*B =', mp.nstr(b * mp.mpf(10) ** 112, 15))
