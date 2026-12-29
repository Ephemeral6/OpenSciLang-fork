"""Adversarial numerical test of the three single-step score bounds that Bai's six-coordinate cover
(PROOF.md f1cbecf, 'Six-coordinate interval cover', program global_source) asserts:
  1. B(p,h) < 8.65 everywhere;  2. B(p,h) < 8.611 unless the step is local;
  3. B(p,h) < 8.571 if h not in [0.62, 0.90],
on 0.54 <= h <= 1.35, 0.72 <= a <= b <= 2, b <= c <= a+b, p = s u + t v in the triangle (s,t >= 0, s+t <= 1),
all squared distances in the plane and across the step >= 0.72.
B(p,h) = P0 + P1(p,h) + S+(2h) + sum_{n>=3} S(nh)  (score units, w = -V), evaluated independently here.
Run: python single_step_test.py NSTARTS NPROC SEED
"""
import sys, time, itertools
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from scipy.integrate import quad
from scipy.special import kve, zeta
from bai_numeric import Plane

PI = np.pi
T = 120 ** (1 / 3)
LO, HI = 0.855, 1.032


def S_of(P, L):
    """S(L) = 2 sum_y (|y|^2+L^2)^-3 at zero shift (Fourier form)."""
    x = 2 * PI * L * P.t
    return PI / (P.A * L ** 4) * (1 + np.sum(x ** 2 * kve(2, x) * np.exp(-x) / 2))


def Splus(P, L):
    t2 = P.t ** 2
    theta = lambda t: 1 + np.sum(np.exp(-PI ** 2 * t2 / t))
    f = lambda t: (t - t ** 4 / 120) * np.exp(-L * L * t) * theta(t)
    val, err = quad(f, 0, T, epsabs=1e-13, epsrel=1e-12, limit=200)
    return PI / P.A * val


def B_of(a, b, c, s, t, h):
    if h < 0.3 or min(a, b) < 0.5 or a * b - ((a + b - c) / 2) ** 2 < 0.1:
        return -1e3  # outside the domain (only reached by infeasible optimizer iterates)
    P = Plane(a, b, c, K=20)
    P0 = -P.in_plane_V(N=60)
    P1 = -P.plane_V(s, t, h)
    far = Splus(P, 2 * h)
    # sum_{n>=3} S(nh): zero mode exactly, oscillating part while non-negligible
    far += PI / (P.A * h ** 4) * (zeta(4) - 1 - 1 / 16)
    n = 3
    while 2 * PI * n * h * P.t.min() < 45 and n < 400:
        x = 2 * PI * n * h * P.t
        far += PI / (P.A * (n * h) ** 4) * np.sum(x ** 2 * kve(2, x) * np.exp(-x) / 2)
        n += 1
    return P0 + P1 + far


def coords(a, b, c, s, t, h):
    m = (a + b - c) / 2
    z = h * h
    # squared distances from p = s u + t v (height h) to 0, u, v, u+v
    def sq(x, y):
        return a * x * x + b * y * y + 2 * m * x * y + z
    d = sq(s, t); e = sq(s - 1, t); f = sq(s, t - 1); g = sq(s - 1, t - 1)
    return d, e, f, g


def unpack(x):
    a, b, c, s, t, h = x
    return a, b, c, s, t, h


def cons_domain(x, hband):
    a, b, c, s, t, h = x
    d, e, f, g = coords(a, b, c, s, t, h)
    out = [a - 0.72, b - a, 2 - b, c - b, a + b - c, s, t, 1 - s - t, d - 0.72, e - 0.72, f - 0.72]
    if hband == 'all':
        out += [h - 0.54, 1.35 - h]
    elif hband == 'low':
        out += [h - 0.54, 0.62 - h]
    elif hband == 'high':
        out += [h - 0.90, 1.35 - h]
    return np.array(out)


def chartvals(x):
    a, b, c, s, t, h = x
    d, e, f, g = coords(a, b, c, s, t, h)
    return [a, b, c, d, e, f], [a, b, d, e, f, g]


def run(job):
    kind, extra, seed = job
    rng = np.random.default_rng(seed)
    # start near HCP-like region with noise, or uniformly
    if rng.random() < 0.5:
        a = rng.uniform(0.85, 1.05); b = a * rng.uniform(1, 1.1); c = b * rng.uniform(1, 1.1)
        c = min(c, a + b); s, t = 1 / 3 + rng.normal(0, 0.05, 2); h = rng.uniform(0.6, 0.95)
    else:
        a = rng.uniform(0.72, 1.6); b = rng.uniform(a, 2); c = rng.uniform(b, a + b)
        s, t = rng.random(2); h = rng.uniform(0.54, 1.35)
    x0 = np.array([a, b, c, s, t, h])
    cons = []
    if kind == 'all':
        cons.append({'type': 'ineq', 'fun': cons_domain, 'args': ('all',)})
    elif kind in ('low', 'high'):
        cons.append({'type': 'ineq', 'fun': cons_domain, 'args': (kind,)})
    else:  # nonlocal: extra = (i, side_i, j, side_j)
        cons.append({'type': 'ineq', 'fun': cons_domain, 'args': ('all',)})
        i, si, j, sj = extra
        def ci(x, i=i, si=si):
            v = chartvals(x)[0][i]
            return LO - v if si == 0 else v - HI
        def cj(x, j=j, sj=sj):
            v = chartvals(x)[1][j]
            return LO - v if sj == 0 else v - HI
        cons += [{'type': 'ineq', 'fun': ci}, {'type': 'ineq', 'fun': cj}]
    try:
        r = minimize(lambda x: -B_of(*x), x0, method='SLSQP', constraints=cons,
                     options={'maxiter': 200, 'ftol': 1e-12},
                     bounds=[(0.6, 2.2), (0.6, 2.2), (0.6, 4.4), (-0.1, 1.1), (-0.1, 1.1), (0.45, 1.45)])
        x = r.x
        feas = all(np.all(c['fun'](x, *c.get('args', ())) >= -1e-7) for c in cons)
        return kind, extra, seed, (B_of(*x) if feas else -np.inf), x, feas
    except Exception as ex:  # domain trouble (e.g. negative area) -> discard start
        return kind, extra, seed, -np.inf, x0, False


if __name__ == '__main__':
    n, nproc, seed0 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    a = 0.971273861 ** 2; h = 0.971273861 * 1.632763 / 2
    print(f"control: B at relaxed HCP = {B_of(a, a, a, 1/3, 1/3, h):.6f}  (must exceed -E_HCP = 8.611070)")
    a = 0.971233695 ** 2
    print(f"control: B at FCC square chart = {B_of(a, a, 2*a, 0.5, 0.5, np.sqrt(a/2)):.6f}  (must exceed 8.610200)")
    jobs = [('all', None, seed0 * 10 ** 6 + k) for k in range(n)]
    jobs += [('low', None, seed0 * 10 ** 6 + 10 ** 5 + k) for k in range(n)]
    jobs += [('high', None, seed0 * 10 ** 6 + 2 * 10 ** 5 + k) for k in range(n)]
    combos = list(itertools.product(range(6), range(2), range(6), range(2)))
    nl = max(1, n // 20)
    for ci, cmb in enumerate(combos):
        for k in range(nl):
            jobs.append(('nonlocal', cmb, seed0 * 10 ** 6 + 3 * 10 ** 5 + ci * 100 + k))
    with Pool(nproc) as pool:
        res = pool.map(run, jobs, chunksize=1)
    names = {'all': ('whole domain', 8.65), 'low': ('h in [0.54,0.62]', 8.571),
             'high': ('h in [0.90,1.35]', 8.571), 'nonlocal': ('non-local steps', 8.611)}
    for kind in ('all', 'low', 'high', 'nonlocal'):
        rs = sorted([r for r in res if r[0] == kind and r[5]], key=lambda r: -r[3])
        nj = sum(1 for r in res if r[0] == kind)
        lab, thr = names[kind]
        print(f"\n{lab}: {len(rs)} feasible local maxima out of {nj} starts; claimed bound {thr}")
        for r in rs[:4]:
            a, b, c, s, t, h = r[4]
            d, e, f, g = coords(a, b, c, s, t, h)
            print(f"  B={r[3]:.6f} margin={thr-r[3]:.6f}  a={a:.4f} b={b:.4f} c={c:.4f} d={d:.4f} e={e:.4f} "
                  f"f={f:.4f} g={g:.4f} h={h:.4f}  combo={r[1]}")
    print(f"\nelapsed {time.time()-t0:.0f} s")
