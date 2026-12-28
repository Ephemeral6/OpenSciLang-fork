import mpmath as mp
import lj

mp.mp.dps = 30
a = mp.mpf('0.96')
# 1. Bessel layer sum vs direct real-space sum (with integral tail) at z=0.7
z = mp.mpf('0.7')
for p in (3, 6):
    for cls in (0, 1):
        R = 400
        s = mp.mpf(0)
        import math
        af = float(a); zf = float(z)
        tot = 0.0
        sh = (0.0, 0.0) if cls == 0 else (af / 2, af / (2 * math.sqrt(3)))
        for i in range(-R, R + 1):
            for j in range(-R, R + 1):
                x = i * af + j * af / 2 + sh[0]; y = j * af * math.sqrt(3) / 2 + sh[1]
                r2 = x * x + y * y
                if r2 < (R * af * 0.8) ** 2:
                    tot += (r2 + zf * zf) ** (-p)
        Rc = R * af * 0.8
        A = math.sqrt(3) / 2 * af * af
        tail = 2 * math.pi / A * (Rc * Rc + zf * zf) ** (1 - p) / (2 * (p - 1))
        print('direct', p, cls, tot + tail, ' bessel', mp.nstr(lj.S(p, a, z, cls), 15))

# 2. positive control: FCC (ABC, h = a sqrt(2/3)) and ideal HCP scale-optimised energies
for name, eps in (('FCC', [1]), ('HCP', [1, -1])):
    M6, M12 = lj.moments(1, eps, [mp.sqrt(mp.mpf(2) / 3)] * len(eps))
    print(name, 'ideal, scale-optimised E =', mp.nstr(-M6 ** 2 / M12, 12))
