# Independent recomputation for verification of 20261226-152300-ephemeral6-08ab
# (which verifies lj-stacking-threshold). V(r)=r^-12-2r^-6, pairs counted once.
# F_p(z) = sum_x [(|x|^2+z^2)^-p - (|x+w|^2+z^2)^-p], triangular lattice side a,
# w=(v1+v2)/3.  2D Poisson summation:
#   sum_x (|x+u|^2+z^2)^-p = (1/A)[pi/((p-1)z^(2p-2)) + sum_{g!=0} cos(g.u) (2pi/Gamma(p)) (|g|/2z)^(p-1) K_{p-1}(|g|z)]
# g = m1 b1 + m2 b2, |g|^2 = (4pi/(sqrt3 a))^2 (m1^2+m2^2-m1 m2), g.w = 2pi(m1+m2)/3.
# G = 2F_3 - F_6 = (different-site minus same-site) pair energy of a layer pair.
# Window of k steps with signs eps: coefficient c = 1[k even] - 1[3 | sum eps] (original minus alternating ref).
import sys, itertools, math
import mpmath as mp
import numpy as np
from scipy.special import kv
from scipy.optimize import minimize

mp.mp.dps = 60
M = 40
shells = {}
for m1 in range(-M, M + 1):
    for m2 in range(-M, M + 1):
        if (m1 + m2) % 3 == 0:
            continue
        q = m1 * m1 + m2 * m2 - m1 * m2
        shells[q] = shells.get(q, 0) + 1
QS = sorted(shells.items())  # complete for q <= M^2*3/4 roughly; we only use q with |g|z<=cut

def F(p, a, z):
    a = mp.mpf(a); z = mp.mpf(z)
    b = 4 * mp.pi / (mp.sqrt(3) * a)
    A = a * a * mp.sqrt(3) / 2
    s = mp.mpf(0)
    for q, cnt in QS:
        g = b * mp.sqrt(q)
        if g * z > 175:
            break
        s += cnt * mp.mpf(3) / 2 * (g / (2 * z)) ** (p - 1) * mp.besselk(p - 1, g * z)
    return 2 * mp.pi / (mp.gamma(p) * A) * s

def G(a, z):
    return 2 * F(3, a, z) - F(6, a, z)

def T(a, z):
    return 2 * F(3, a, z)

def ck(k):
    return (1 if k % 2 == 0 else 0) - (1 if k % 3 == 0 else 0)

def B(a, l, K=40):
    return mp.fsum(ck(k) * G(a, k * mp.mpf(l)) for k in range(2, K + 1) if ck(k) != 0)

# float version for optimisation
SH = np.array([q for q, _ in QS], float); CN = np.array([c for _, c in QS], float)
def Ff(p, a, z):
    b = 4 * math.pi / (math.sqrt(3) * a); A = a * a * math.sqrt(3) / 2
    g = b * np.sqrt(SH)
    m = g * z < 700
    gg = g[m]
    return 2 * math.pi / (math.gamma(p) * A) * np.sum(CN[m] * 1.5 * (gg / (2 * z)) ** (p - 1) * kv(p - 1, gg * z))
def Gf(a, z):
    return 2 * Ff(3, a, z) - Ff(6, a, z)

def delta_word(eps, h, a, K=24):
    n = len(eps); tot = 0.0
    for i in range(n):
        H = 0.0; S = 0
        for k in range(1, K + 1):
            H += h[(i + k - 1) % n]; S += eps[(i + k - 1) % n]
            if k < 2:
                continue
            c = (1 if k % 2 == 0 else 0) - (1 if S % 3 == 0 else 0)
            if c:
                tot += c * Gf(a, H)
    return tot / n

def realspace_F(p, a, z, R=600):
    # direct sum over lattice points in disc |x|<=R*a, both cosets truncated by the same disc of x
    i = np.arange(-R, R + 1)
    I, J = np.meshgrid(i, i, indexing='ij')
    X = a * (I + 0.5 * J); Y = a * (math.sqrt(3) / 2) * J
    m = X * X + Y * Y <= (R * a * 0.85) ** 2
    X = X[m]; Y = Y[m]
    wx, wy = a * 0.5, a * math.sqrt(3) / 6  # (v1+v2)/3
    s0 = (X * X + Y * Y + z * z) ** (-p)
    s1 = ((X + wx) ** 2 + (Y + wy) ** 2 + z * z) ** (-p)
    return float(np.sum(np.sort(s0 - s1)))

if __name__ == '__main__':
    part = sys.argv[1]
    if part == 'cross':
        for (a, z) in [(0.96, 1.12), (0.99, 1.7), (0.96, 1.0)]:
            for p in (3, 6):
                print('cross a=%g z=%g p=%d bessel=%.15e real=%.15e' % (a, z, p, float(F(p, a, z)), realspace_F(p, a, z)))
    if part == 'root':
        A96 = mp.mpf('0.96')
        lo = mp.mpf('0.561807'); hi = mp.mpf('0.561808')
        print('B(0.96,0.561807)=', mp.nstr(B(A96, lo), 15)); print('B(0.96,0.561808)=', mp.nstr(B(A96, hi), 15))
        for e in ['0.561807233054251', '0.561807233054252']:
            print('B(0.96,%s)=' % e, mp.nstr(B(A96, mp.mpf(e)), 10))
        r = mp.findroot(lambda l: B(A96, l), (lo, hi), solver='anderson', tol=mp.mpf(10) ** -55)
        print('root l0 =', mp.nstr(r, 45))
        print('B at root', mp.nstr(B(A96, r), 5))
        for a in ['0.96', '0.965', '0.97', '0.98', '0.99']:
            print('B(%s, l0) =' % a, mp.nstr(B(mp.mpf(a), r), 12))
        print('B(0.96,0.5618) =', mp.nstr(B(A96, mp.mpf('0.5618')), 15))
    if part == 'sparse':
        a = mp.mpf('0.96'); h = mp.mpf('0.5618'); N = 100000
        tot = mp.mpf(0)
        for k in range(2, 41):
            c = ck(k)
            if c:
                tot += c * ((N - k) * G(a, k * h) + k * G(a, k * h + 10)) / N
        print('sparse gap delta =', mp.nstr(tot, 15))
    if part == 'words':
        Ls = float(sys.argv[2]) if len(sys.argv) > 2 else 0.5618072330542515
        rng = np.random.default_rng(1)
        seen = set(); results = []
        for n in range(1, 7):
            for eps in itertools.product([1, -1], repeat=n):
                if n % 2 == 0 and all(eps[j] == -eps[j - 1] for j in range(n)):
                    continue  # alternating reference itself
                variants = []
                for w in (eps, tuple(-e for e in eps), eps[::-1], tuple(-e for e in eps[::-1])):
                    variants += [w[r:] + w[:r] for r in range(n)]
                key = min(variants)
                if key in seen:
                    continue
                seen.add(key)
                f = lambda x: delta_word(key, x[:n], x[n]) * 1e6
                best = None
                starts = [np.r_[np.full(n, Ls), 0.96]] + [np.r_[Ls + rng.exponential(0.05, n), rng.uniform(0.96, 0.99)] for _ in range(4)]
                HMAX = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0
                grid = [Ls, Ls + 1e-4, Ls + 0.01, 0.6, 1.2 - Ls, 0.7]
                for combo in itertools.product(grid, repeat=n) if n <= 4 else [rng.choice(grid, n) for _ in range(300)]:
                    for a0 in (0.96, 0.99):
                        v = f(np.r_[np.array(combo), a0])
                        if v < -1e-6:
                            print('NEGATIVE grid', key, combo, a0, v)
                for x0 in starts:
                    res = minimize(f, x0, method='L-BFGS-B', bounds=[(Ls, HMAX)] * n + [(0.96, 0.99)])
                    if best is None or res.fun < best.fun:
                        best = res
                results.append((best.fun, key, best.x))
        results.sort(key=lambda t: t[0])
        print('words checked', len(results), 'with L*=%.16f' % Ls)
        for fun, key, x in results[:8]:
            print('min delta*1e6=%.6e word=%s h=%s a=%.6f' % (fun, ''.join('+' if e > 0 else '-' for e in key), np.round(x[:-1], 6).tolist(), x[-1]))
        print('largest min delta*1e6=%.6e' % results[-1][0])
        # a slightly lower bound must make ABC negative
        print('ABC delta at h=L*-1e-6, a=0.96: %.6e' % delta_word((1,), [Ls - 1e-6], 0.96))
    if part == 'consts':
        L = 0.561807; U = 0.561808
        worst = {}
        def upd(name, val, kind):
            if name not in worst:
                worst[name] = (val, kind)
            else:
                v, _ = worst[name]
                worst[name] = (min(v, val) if kind == '>' else max(v, val), kind)
        for a in np.linspace(0.96, 0.99, 31):
            for l in (L, (L + U) / 2, U):
                F3 = lambda z: Ff(3, a, z); F4 = lambda z: Ff(4, a, z); F6 = lambda z: Ff(6, a, z); F7 = lambda z: Ff(7, a, z)
                Gz = lambda z: 2 * F3(z) - F6(z); Tz = lambda z: 2 * F3(z)
                z = 2 * l
                upd('dG/da(2l) > 0.08', 12 / a * (F6(z) - F3(z) + z * z * (F4(z) - F7(z))), '>')
                upd('dG/dl(2l) > 0.4', 48 * l * (F7(z) - F4(z)), '>')
                upd('G(2l) > 0.00033', Gz(z), '>'); upd('G(2l) < 0.007', Gz(z), '<')
                upd('G(1.2) > 0.008', Gz(1.2), '>'); upd('T(1.2) < 0.055', Tz(1.2), '<')
                upd('G(3l) > 0.000315', Gz(3 * l), '>'); upd('G(1.2+L) < 0.00026', Gz(1.2 + L), '<')
                upd('F3(3L) < 0.0003', F3(3 * L), '<'); upd('F4(3L) < 0.00027', F4(3 * L), '<')
                upd('F7/F4(3L) < 0.35', F7(3 * L) / F4(3 * L), '<'); upd('F4(1.84) > 0.00004', F4(1.84), '>')
                upd('F4(4L) < 0.0000015', F4(4 * L), '<'); upd('T(4L) < 0.000005', Tz(4 * L), '<')
        for k, (v, kind) in worst.items():
            thr = float(k.split(kind)[1])
            ok = v > thr if kind == '>' else v < thr
            print('%-22s worst=%.6e  %s' % (k, v, 'OK' if ok else 'FAIL'))
    if part == 'three':
        for a in [0.96, 0.97, 0.98, 0.99]:
            for b in [0.6857, 0.8, 1.0, 2.0, 5.0, 50.0]:
                d = delta_word([1, 1, 1], [0.5, 0.5, b], a, K=30)
                print('three-step a=%.2f b=%g delta=%.6f' % (a, b, d))
