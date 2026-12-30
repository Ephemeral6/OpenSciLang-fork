# Float prototype (not a proof): minimum of the layer-pair relaxed bound
# G(lam,h) = e_tri(lam) + (1/3)[sum_k I(s_k,h_k,lam) + sum_{i,n>=2} min_s I(s,zeta_{i,n},lam)]
# where adjacent offsets s_k are restricted to a class (all / on(sig) / out(sig)).
import sys, numpy as np
from scipy.optimize import minimize

N = 12
I_, J_ = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1))
I_ = I_.ravel().astype(float); J_ = J_.ravel().astype(float)
Q0 = I_**2 + I_ * J_ + J_**2
A = np.sqrt(3) / 2
RT = np.sqrt(3) / 2 * N  # all omitted points have |p| >= RT


def phi(q):
    q3 = q * q * q
    return 1 / (q3 * q3) - 2 / q3


def Isum(a, b, z, lam):
    x = I_ + a; y = J_ + b
    q = lam * lam * (x * x + x * y + y * y + z * z)
    # crude tail: mean field outside radius RT
    tail = -(2 * np.pi / A) * lam**-6 * 0.25 * (RT**2 + z * z) ** -2
    return phi(q).sum() + tail


def MF(z, lam):
    return np.pi / A * (lam**-12 * z**-10 / 5 - lam**-6 * z**-4)


def etri(lam):
    q = lam * lam * Q0[Q0 > 0]
    return 0.5 * (phi(q).sum() - (2 * np.pi / A) * lam**-6 * 0.25 * RT**-4)


# fundamental triangle sample: b>=0, a>=b, a+b/2<=1/2
pts = []
for a in np.linspace(0, 0.5, 26):
    for b in np.linspace(0, 1 / 3, 18):
        if a >= b - 1e-12 and a + b / 2 <= 0.5 + 1e-12:
            pts.append((a, b))
pts = np.array(pts)


def cdist2(a, b, a0, b0):
    x = a - a0; y = b - b0
    return x * x + x * y + y * y


def mins(z, lam, cls, sig):
    if z > 2.2:
        return MF(z, lam)
    if cls == 'all':
        P = pts
    elif cls == 'on':
        P = pts[cdist2(pts[:, 0], pts[:, 1], 0, 0) <= sig**2]
        if len(P) == 0: P = np.array([[0.0, 0.0]])
    else:
        P = pts[cdist2(pts[:, 0], pts[:, 1], 1 / 3, 1 / 3) >= sig**2]
    v = [Isum(a, b, z, lam) for a, b in P]
    k = int(np.argmin(v))
    # local polish
    def f(p):
        a, b = p
        if cls == 'on' and cdist2(a, b, 0, 0) > sig**2: return 1e3
        if cls == 'out' and cdist2(a, b, 1 / 3, 1 / 3) < sig**2: return 1e3
        return Isum(a, b, z, lam)
    r = minimize(f, P[k], method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-9})
    return min(v[k], r.fun)


def G(p, cls, sig, hmin):
    lam, h1, h2, h3 = p
    hs = [h1, h2, h3]
    if min(hs) < hmin or lam < 0.3: return 1e3
    tot = etri(lam)
    tot += (mins(h1, lam, 'all', 0) + mins(h2, lam, 'all', 0) + mins(h3, lam, cls, sig)) / 3
    for i0 in range(3):
        z = hs[i0 % 3]
        for n in range(2, 400):
            z += hs[(i0 + n - 1) % 3]
            tot += (mins(z, lam, 'all', 0) if z <= 2.2 else MF(z, lam)) / 3
    return tot


if __name__ == '__main__':
    cls = sys.argv[1]; sig = float(sys.argv[2]); hmin = float(sys.argv[3])
    rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 0)
    best = None
    starts = [[0.971, 0.8165, 0.8165, 0.8165], [0.968, 0.823, 0.823, 0.971]]
    for _ in range(int(sys.argv[5]) if len(sys.argv) > 5 else 6):
        starts.append([rng.uniform(0.8, 1.2)] + list(rng.uniform(hmin, 1.3, 3)))
    for s0 in starts:
        s0 = [s0[0]] + [max(hmin, v) for v in s0[1:]]
        r = minimize(lambda p: G(p, cls, sig, hmin), s0, method='Nelder-Mead',
                     options={'xatol': 1e-6, 'fatol': 1e-9, 'maxiter': 1500})
        print(cls, sig, hmin, 'start', np.round(s0, 4), '->', np.round(r.x, 6), r.fun, flush=True)
        if best is None or r.fun < best[1]: best = (r.x, r.fun)
    print('BEST', cls, sig, hmin, best[0], best[1])
