"""Adversarial numerical tests of the remaining computed claims in Bai's PROOF.md (f1cbecf):
 G1 compactness: if -E > 8.61 then b < 1.95 and max(h,h') < 1.30   -> maximize -E on b >= 1.95 / h' >= 1.30
 G2 small gaps:  -E < 8.611 for 0 <= h <= 0.54, h <= h' <= 1.30, a <= b <= 2   -> maximize -E there
 G3 ABAB support: X in [0.855,1.032]^6 (triangular chart (a,b,c,d,e,f) or square chart (a,b,d,e,f,g))
                  implies E_B >= e_HCP (square chart strictly)  -> minimize E_B on each box
 G4 convexity of S(L) and S+(L) for L >= 1.08 (finite differences on random planes)
Crystals: Lambda = P + Z (s, H), t = (p, h), h' = H - h, s = p + q (fractional shifts).
P must be the plane of the two shortest vectors of Lambda: imposed as H^2 + dist(s,P)^2 >= b.
Run: python global_test.py NSTARTS NPROC SEED
"""
import sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from bai_numeric import Plane, energy_two_site, energy_abab, direct_plane_V, f0sum, PI
from single_step_test import S_of, Splus

EHCP = -8.611070459


def plane_near(P, s1, s2, z):
    if z < 0.6:
        return direct_plane_V(P, s1, s2, z, N=60)
    return P.plane_V(s1, s2, z)


def energy(a, b, c, p, q, h, hp):
    """two-site energy; near layers by direct sum when low."""
    if h + hp < 0.3 or a * b - ((a + b - c) / 2) ** 2 < 0.05 or min(a, b) < 0.3:
        return 1e3
    P = Plane(a, b, c, K=24)
    E = energy_two_site(P, p, q, h, hp, with_near=False)
    return E + P.in_plane_V() + 0.5 * (plane_near(P, p[0], p[1], h) + plane_near(P, q[0], q[1], hp))


def dist2_to_plane_lattice(a, b, c, x, y):
    m = (a + b - c) / 2
    best = np.inf
    for i in range(-2, 3):
        for j in range(-2, 3):
            X, Y = x - np.floor(x) + i, y - np.floor(y) + j
            best = min(best, a * X * X + b * Y * Y + 2 * m * X * Y)
    return best


def min_pair_d2(a, b, c, p, q, h, hp):
    """smallest squared distance in the crystal (plane, across steps, Lambda's own third vector)."""
    return min(a, dist2_to_plane_lattice(a, b, c, *p) + h * h, dist2_to_plane_lattice(a, b, c, *q) + hp * hp,
               dist2_to_plane_lattice(a, b, c, p[0] + q[0], p[1] + q[1]) + (h + hp) ** 2)


def unpack(x):
    a, b, c, p1, p2, q1, q2, h, hp = x
    return a, b, c, (p1, p2), (q1, q2), h, hp


def base_cons(x, bmax):
    a, b, c, p, q, h, hp = unpack(x)
    s1, s2 = p[0] + q[0], p[1] + q[1]
    red = dist2_to_plane_lattice(a, b, c, s1, s2) + (h + hp) ** 2 - b
    return np.array([a - 0.5, b - a, bmax - b, c - b, a + b - c, h, hp - h, red,
                     min_pair_d2(a, b, c, p, q, h, hp) - 0.5])


def run(job):
    kind, seed = job
    rng = np.random.default_rng(seed)
    if kind == 'wide':
        a = rng.uniform(0.6, 1.5); b = rng.uniform(1.95, 3.0); c = rng.uniform(b, a + b)
        h = rng.uniform(0.3, 1.0); hp = h + rng.uniform(0, 0.8)
        extra = [lambda x: x[1] - 1.95]; bmax = 4.0
    elif kind == 'tall':
        a = rng.uniform(0.6, 1.2); b = rng.uniform(a, 2.0); c = rng.uniform(b, a + b)
        hp = rng.uniform(1.3, 1.8); h = rng.uniform(0, hp)
        extra = [lambda x: x[8] - 1.30]; bmax = 2.0
    else:  # small
        a = rng.uniform(0.72, 1.4); b = rng.uniform(a, 2.0); c = rng.uniform(b, a + b)
        h = rng.uniform(0, 0.54); hp = rng.uniform(max(h, 0.5), 1.3)
        extra = [lambda x: 0.54 - x[7], lambda x: 1.30 - x[8]]; bmax = 2.0
    p = rng.random(2); q = rng.random(2)
    x0 = np.array([a, b, c, p[0], p[1], q[0], q[1], h, hp])
    cons = [{'type': 'ineq', 'fun': base_cons, 'args': (bmax,)}] + [{'type': 'ineq', 'fun': f} for f in extra]
    f = lambda x: energy(*unpack(x))
    try:
        r = minimize(f, x0, method='SLSQP', constraints=cons, options={'maxiter': 300, 'ftol': 1e-12},
                     bounds=[(0.5, 4), (0.5, 4), (0.5, 8), (-3, 3), (-3, 3), (-3, 3), (-3, 3), (0, 2), (0, 2.5)])
        x = r.x
        feas = all(np.all(np.atleast_1d(cc['fun'](x, *cc.get('args', ()))) >= -1e-7) for cc in cons)
        return kind, seed, (f(x) if feas else np.inf), x, feas
    except Exception:
        return kind, seed, np.inf, x0, False


def chart(a, b, c, s, t, h):
    m = (a + b - c) / 2
    sq = lambda x, y: a * x * x + b * y * y + 2 * m * x * y + h * h
    d, e, f, g = sq(s, t), sq(s - 1, t), sq(s, t - 1), sq(s - 1, t - 1)
    return [a, b, c, d, e, f], [a, b, d, e, f, g]


def run_abab(job):
    ch, seed = job
    rng = np.random.default_rng(seed)
    a = rng.uniform(0.86, 1.03); b = rng.uniform(0.86, 1.03)
    if ch == 0:
        c = rng.uniform(0.86, 1.03); s0 = 1 / 3; h0 = np.sqrt(a * 2 / 3)
    else:
        c = a + b; s0 = 0.5; h0 = np.sqrt(a / 2)
    x0 = np.array([a, b, c, s0 + rng.normal(0, 0.03), s0 + rng.normal(0, 0.03), h0 * rng.uniform(0.95, 1.05)])
    def box(x):
        v = np.array(chart(*x)[ch])
        return np.concatenate([v - 0.855, 1.032 - v, [x[5] - 0.3]])
    f = lambda x: energy_abab(Plane(x[0], x[1], x[2], K=24), (x[3], x[4]), x[5])
    try:
        r = minimize(f, x0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': box}],
                     options={'maxiter': 300, 'ftol': 1e-13})
        feas = np.all(box(r.x) >= -1e-8)
        return ch, seed, (f(r.x) if feas else np.inf), r.x, feas
    except Exception:
        return ch, seed, np.inf, x0, False


if __name__ == '__main__':
    n, nproc, seed0 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    t0 = time.time()
    a = 0.971273861 ** 2
    print(flush=True)
    print(f"control: energy() at relaxed HCP = {energy(a, a, a, (1/3, 1/3), (-1/3, -1/3), 0.792937, 0.792937):.9f}")
    jobs = [(k, seed0 * 10 ** 6 + i + 10 ** 5 * j) for j, k in enumerate(('wide', 'tall', 'small')) for i in range(n)]
    with Pool(nproc) as pool:
        res = pool.map(run, jobs, chunksize=1)
        res2 = pool.map(run_abab, [(ch, seed0 * 10 ** 6 + 5 * 10 ** 5 + ch * 10 ** 4 + i)
                                   for ch in (0, 1) for i in range(n)], chunksize=1)
    claims = {'wide': ('G1 wide b >= 1.95', '-E <= 8.61'), 'tall': ("G1 tall h' >= 1.30", '-E <= 8.61'),
              'small': ('G2 small gap h <= 0.54', '-E < 8.611')}
    for kind in ('wide', 'tall', 'small'):
        rs = sorted([r for r in res if r[0] == kind and r[4]], key=lambda r: r[2])
        print(f"\n{claims[kind][0]}: {len(rs)} feasible local minima of E from {n} starts; claim {claims[kind][1]}")
        for r in rs[:3]:
            a, b, c, p, q, h, hp = unpack(r[3])
            print(f"  E={r[2]:.6f} (-E={-r[2]:.6f})  a={a:.4f} b={b:.4f} c={c:.4f} p=({p[0]%1:.3f},{p[1]%1:.3f}) "
                  f"q=({q[0]%1:.3f},{q[1]%1:.3f}) h={h:.4f} h'={hp:.4f} minpair^2={min_pair_d2(a,b,c,p,q,h,hp):.4f}")
    for ch, lab in ((0, 'triangular'), (1, 'square')):
        rs = sorted([r for r in res2 if r[0] == ch and r[4]], key=lambda r: r[2])
        print(f"\nG3 ABAB support, {lab} chart box: {len(rs)} feasible local minima from {n} starts; "
              f"claim E_B >= e_HCP = {EHCP}{' strictly' if ch else ''}")
        for r in rs[:3]:
            x = r[3]
            print(f"  E_B={r[2]:.9f}  E_B - e_HCP = {r[2]-EHCP:.3e}  chart values = "
                  + ' '.join(f'{v:.4f}' for v in chart(*x)[ch]))
    # G4 convexity
    rng = np.random.default_rng(seed0 + 99)
    worst_S = worst_Sp = np.inf
    for _ in range(300):
        a = rng.uniform(0.72, 2); b = rng.uniform(a, 2); c = rng.uniform(b, a + b)
        P = Plane(a, b, c, K=20)
        for L in np.linspace(1.08, 3.0, 9):
            hh = 1e-3
            d2 = (S_of(P, L + hh) - 2 * S_of(P, L) + S_of(P, L - hh * (L > 1.0805))) / hh ** 2 if L > 1.0805 else \
                (S_of(P, L + 2 * hh) - 2 * S_of(P, L + hh) + S_of(P, L)) / hh ** 2
            e2 = (Splus(P, L + 2 * hh) - 2 * Splus(P, L + hh) + Splus(P, L)) / hh ** 2
            worst_S = min(worst_S, d2 * L ** 6); worst_Sp = min(worst_Sp, e2 * L ** 6)
    print(f"\nG4 convexity on 300 random reduced planes, L in [1.08,3]: min L^6 S'' = {worst_S:.4f}, "
          f"min L^6 S+'' = {worst_Sp:.4f}  (claim: both > 0)")
    print(f"\nelapsed {time.time()-t0:.0f} s")
