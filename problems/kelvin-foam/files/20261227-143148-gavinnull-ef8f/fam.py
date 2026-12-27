"""Power-family checks.
  python fam.py kelvin      bcc Voronoi = Kelvin, compare with closed form
  python fam.py a15pert     A15: random site moves (all 8 sites, max 0.01 in a box of 4) and
                            lattice shear, re-solve equal volume, compare S
  python fam.py a15descent  A15: from a perturbed start, minimise S over all sites + lattice
                            (power family, no symmetry) and see where it lands
  python fam.py z           Z phase, P6/mmm 3f+2d+2e(0,0,+-z): minimise S over (z, c/a)
  python fam.py sigma       sigma phase from P4_2/mnm Wyckoff positions: Voronoi faces,
                            equal-volume S, minimise S over 7 coordinates + c/a
"""
import sys, math, time
import numpy as np
from scipy.optimize import minimize
from powopt import equal_volume, cart, face_sig
from exact_ac import structure

rng = np.random.default_rng(7)


def to_float(L, sites):
    return [tuple(float(x) for x in r) for r in L], [tuple(float(x) for x in p) for p in sites]


def kelvin():
    L = [(4.0, 0, 0), (0, 4.0, 0), (2.0, 2.0, 2.0)]
    S, w, cells, dv = equal_volume(L, [(0.0, 0, 0)])
    ref = 3 * 2 ** (2 / 3) * (1 + 2 * math.sqrt(3)) / 4
    print('Kelvin: S = %.16f, closed form 3*2^(2/3)(1+2sqrt3)/4 = %.16f, faces %s' % (S, ref, face_sig(cells)))


def a15_base():
    L, sites, nw = structure('a15')
    L, sites = to_float(L, sites)
    w0 = [0.0396842] * nw + [0.0] * (len(sites) - nw)
    return L, sites, w0


def a15pert():
    L, sites, w0 = a15_base()
    S0, w, cells, dv = equal_volume(L, sites, w0)
    print('A15 equal-volume S0 = %.15f, w(2a)-w(6c) = %.15f, vol dev %.1e, faces %s'
          % (S0, w[0] - w[2], dv, face_sig(cells)))
    for k in range(10):
        st = [tuple(p[m] + rng.uniform(-0.01, 0.01) for m in range(3)) for p in sites]
        E = np.eye(3) + (rng.uniform(-0.003, 0.003, (3, 3)) if k >= 5 else 0)
        E /= np.linalg.det(E) ** (1 / 3)
        Lp = [tuple(np.array(r) @ E) for r in L]
        stp = [tuple(np.array(p) @ E) for p in st]
        S, w2, cells, dv = equal_volume(Lp, stp, w)
        print('  move %d (%s): S - S0 = %+.3e, vol dev %.1e, faces %s'
              % (k, 'sites+lattice' if k >= 5 else 'sites', S - S0, dv, face_sig(cells)))


def pack(sites, E):
    return np.concatenate([np.array(sites[1:]).ravel(), E.ravel()])


def a15descent():
    L, sites, w0 = a15_base()
    S0, w, _, _ = equal_volume(L, sites, w0)
    n = len(sites)
    st0 = np.array(sites) + rng.uniform(-0.05, 0.05, (n, 3))
    st0[0] = sites[0]
    E0 = np.eye(3) + rng.uniform(-0.01, 0.01, (3, 3))
    state = {'w': w}

    def f(x):
        st = np.vstack([sites[0], x[:3 * (n - 1)].reshape(n - 1, 3)])
        E = x[3 * (n - 1):].reshape(3, 3)
        E = E / abs(np.linalg.det(E)) ** (1 / 3)
        Lp = [tuple(np.array(r) @ E) for r in L]
        stp = [tuple(p @ E) for p in st]
        try:
            S, wn, cells, dv = equal_volume(Lp, stp, state['w'])
        except Exception:
            return 10.0
        state['w'] = wn
        return S

    x0 = np.concatenate([st0[1:].ravel(), E0.ravel()])
    print('A15 descent: start S = %.12f (S0 = %.15f)' % (f(x0), S0))
    t = time.time()
    r = minimize(f, x0, method='BFGS', options={'gtol': 1e-10, 'maxiter': 400, 'eps': 1e-7})
    print('  BFGS: S = %.15f, S - S0 = %+.2e, iters %d, %s, %.0f s' % (r.fun, r.fun - S0, r.nit, r.message, time.time() - t))


def zphase(x):
    z, ca = x
    a = 1.0
    L = [(a, 0.0, 0.0), (-a / 2, a * math.sqrt(3) / 2, 0.0), (0.0, 0.0, a * ca)]
    fr = [(0.5, 0, 0), (0, 0.5, 0), (0.5, 0.5, 0), (1 / 3, 2 / 3, 0.5), (2 / 3, 1 / 3, 0.5), (0, 0, z), (0, 0, 1 - z)]
    return L, [cart(L, p) for p in fr]


def z():
    L, s = zphase((0.25, 1.0))
    S, w, cells, dv = equal_volume(L, s, [0.0] * 7, maxit=0)
    print('Z Voronoi (z=0.25, c/a=1): faces', face_sig(cells))
    state = {'w': np.zeros(7)}

    def f(x):
        L, s = zphase(x)
        try:
            S, w, cells, dv = equal_volume(L, s, state['w'])
        except Exception:
            return 10.0
        state['w'] = w
        return S
    best = None
    for x0 in [(0.25, 1.0), (0.22, 0.95), (0.28, 1.05)]:
        state['w'] = np.zeros(7)
        r = minimize(f, x0, method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-14, 'maxiter': 2000})
        print('  start %s -> z = %.7f, c/a = %.7f, S = %.12f' % (x0, r.x[0], r.x[1], r.fun))
        if best is None or r.fun < best.fun:
            best = r
    L, s = zphase(best.x)
    S, w, cells, dv = equal_volume(L, s, state['w'])
    print('  best: S = %.12f, vol dev %.1e, faces %s, weights %s' % (S, dv, face_sig(cells), np.round(w - w[0], 8)))
    r = minimize(lambda t: f((t[0], 1.013636)), [best.x[0]], method='Nelder-Mead',
                 options={'xatol': 1e-10, 'fatol': 1e-14})
    print('  c/a fixed at 1.013636: z = %.7f, S = %.12f' % (r.x[0], r.fun))
    print('  kelvin-flat-tcp all-vertex optimum: 5.312246703393')


OPS = [lambda x, y, z: (x, y, z), lambda x, y, z: (-x, -y, z), lambda x, y, z: (-y + .5, x + .5, z + .5),
       lambda x, y, z: (y + .5, -x + .5, z + .5), lambda x, y, z: (-x + .5, y + .5, -z + .5),
       lambda x, y, z: (x + .5, -y + .5, -z + .5), lambda x, y, z: (y, x, -z), lambda x, y, z: (-y, -x, -z)]


def sigma_sites(p):
    x4f, x1, y1, x2, y2, xj, zj, ca = p
    orbits = [(0, 0, 0), (x4f, x4f, 0), (x1, y1, 0), (x2, y2, 0), (xj, xj, zj)]
    fr, cls = [], []
    for o, rep in enumerate(orbits):
        pts = []
        same = lambda q, u: max(min(abs(q[k] - u[k]) % 1, 1 - abs(q[k] - u[k]) % 1) for k in range(3)) < 1e-6
        for op in OPS:
            for sgn in (1, -1):      # the 8 listed operations and their products with inversion
                q = tuple((c % 1.0) for c in op(*[sgn * t for t in rep]))
                if not any(same(q, u) for u in pts):
                    pts.append(q)
        fr += pts
        cls += [o] * len(pts)
    L = [(1.0, 0, 0), (0, 1.0, 0), (0, 0, ca)]
    return L, [cart(L, q) for q in fr], cls


def sigma():
    # typical CrFe-type sigma parameters recalled from memory (source not
    # checked); used only as a starting point.  "literature positions" below
    # refers to this start.
    p0 = [0.3981, 0.4632, 0.1316, 0.7376, 0.0653, 0.1823, 0.2524, 0.5176]
    L, s, cls = sigma_sites(p0)
    from collections import Counter
    print('sigma: %d sites, orbit sizes %s' % (len(s), sorted(Counter(cls).items())))
    S, w, cells, dv = equal_volume(L, s, [0.0] * len(s), maxit=0)
    print('  Voronoi faces per orbit:', [(o, face_sig([cells[i] for i in range(len(s)) if cls[i] == o])) for o in range(5)])
    S, w, cells, dv = equal_volume(L, s)
    print('  equal-volume power diagram at literature positions: S = %.12f, vol dev %.1e' % (S, dv))
    state = {'w': w}

    def f(p):
        L, s, cls = sigma_sites(p)
        try:
            S, w, cells, dv = equal_volume(L, s, state['w'])
        except Exception:
            return 10.0
        if face_sig(cells) != [(((5, 12),), 10), (((5, 12), (6, 2)), 16), (((5, 12), (6, 3)), 4)]:
            return 10.0
        state['w'] = w
        return S
    t = time.time()
    r = minimize(f, p0, method='Nelder-Mead', options={'xatol': 1e-8, 'fatol': 1e-13, 'maxiter': 6000, 'maxfev': 8000})
    print('  Nelder-Mead: S = %.12f, params %s, nfev %d, %.0f s' % (r.fun, np.round(r.x, 7).tolist(), r.nfev, time.time() - t))
    for k in range(2):          # restarts with a fresh simplex
        r = minimize(f, r.x, method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-14, 'maxfev': 6000,
                                                            'initial_simplex': r.x + np.vstack([np.zeros(8), 0.003 * np.eye(8)])})
        print('  restart %d: S = %.12f, params %s, nfev %d' % (k + 1, r.fun, np.round(r.x, 7).tolist(), r.nfev))
    r2 = minimize(f, r.x, method='Powell', options={'xtol': 1e-9, 'ftol': 1e-14, 'maxfev': 6000})
    print('  Powell polish (coordinates are periodic mod 1): S = %.12f, params %s' % (r2.fun, np.round(r2.x, 7).tolist()))
    print('  kelvin-flat-tcp all-vertex optimum: 5.301326413492')


if __name__ == '__main__':
    {'kelvin': kelvin, 'a15pert': a15pert, 'a15descent': a15descent, 'z': z, 'sigma': sigma}[sys.argv[1]]()
