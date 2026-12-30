"""Numerical supremum of the per-layer majorant used in the small-gap step
("Exclusion of the smaller gaps") of X. Bai's two-atom proof (PC-90740 PROOF.md).

Score convention: w(s) = 2 s^-3 - s^-6 = -V(sqrt s); -2E = C0 + C(p,h) + C(q,h') + 2C(p+q,H) + ...
Outer point G = (a, b, m, h, h').  For each layer the horizontal shift is maximised
separately, as in the text; the only coupling kept is the text's D test
(4 s_z >= D = max(0, b - H^2) for at least one of p, q).

  Mstar(G) = C0 + max(M_D(h)+M(h'), M(h)+M_D(h')) + 2 M_b(H) + sum of true far-layer maxima
  MB(G)    = same, but far layers replaced by the text's Fourier bound R(L) (its `tail`)

Both are pointwise lower bounds for the text's box bound on any box containing G.
Usage:  python msup.py de SEED NWORKERS MAXITER WHICH   (differential evolution; WHICH 0 = Mstar, 1 = MB)
        python msup.py ms NSAMP NWORKERS NLOC WHICH     (Sobol multistart + Nelder-Mead)
        python msup.py eval a b m h h'                  (evaluate one point, print shifts)
        python msup.py sharp a b m h h'                 (near pair under the sharper coupling)
Numerics only (float64); see cert.py for the rigorous point bound.
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize, differential_evolution

RC = 7.0
TH = 17.222


def w(s):
    return 2.0 / s**3 - 1.0 / s**6


class Plane:
    def __init__(s, a, b, m):
        s.a, s.b, s.m = a, b, m
        s.AP = np.sqrt(a * b - m * m)
        N = int(np.ceil(RC / np.sqrt(0.75 * a))) + 2
        I, J = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing='ij')
        s.I = I.ravel().astype(float)
        s.J = J.ravel().astype(float)

    def Q(s, X, Y):
        return s.a * X * X + 2 * s.m * X * Y + s.b * Y * Y

    def C(s, x, y, L, chunk=128):
        # evaluated in small blocks: large fresh allocations were very slow on the server used
        if len(x) > chunk:
            parts = [s.C(x[k:k + chunk], y[k:k + chunk], L) for k in range(0, len(x), chunk)]
            return np.concatenate([p[0] for p in parts]), np.concatenate([p[1] for p in parts])
        X = x[:, None] - s.I[None, :]
        Y = y[:, None] - s.J[None, :]
        q = s.Q(X, Y)
        S = q + L * L
        val = np.where(q <= RC * RC, w(np.maximum(S, 1e-3)), 0.0).sum(1)
        val += np.pi / (s.AP * (RC * RC + L * L) ** 2)
        return val, S.min(1)

    def C0(s):
        q = s.Q(s.I, s.J)
        mk = (q > 0) & (q <= RC * RC)
        return w(q[mk]).sum() + np.pi / (s.AP * RC**4)

    def sz(s, x, y):
        return s.Q(x - 0.5, y - 0.5)


def layer_max(pl, L, dmin, D=None, ng=72, nref=4):
    """max of C(z,L) over z=xu+yv, x,y in [0,1], with all squared distances >= dmin
    and, if D is given, 4 s_z >= D.  Returns (value, (x,y)).
    (-inf, None) means that no admissible shift was FOUND (grid, local search and ellipse
    search all failed); it is not a certificate that the admissible set is empty."""
    g = np.arange(ng) / ng
    X, Y = np.meshgrid(g, g, indexing='ij')
    X = X.ravel(); Y = Y.ravel()
    val, mind = pl.C(X, Y, L)
    sep = mind >= dmin
    feas = sep.copy()
    if D is not None:
        feas &= 4 * pl.sz(X, Y) >= D
    if feas.any():
        idx = np.where(feas)[0]
        order = idx[np.argsort(-val[idx])]
        best = (val[order[0]], (X[order[0]], Y[order[0]]))
    elif sep.any():
        # no grid point passes the D test: start the local search from the separated grid
        # points closest to passing it (largest s_z); the ellipse search below also runs
        idx = np.where(sep)[0]
        order = idx[np.argsort(-pl.sz(X[idx], Y[idx]))]
        best = (-np.inf, None)
    else:
        order = np.argsort(-mind)
        best = (-np.inf, None)
    near = [(i, j) for i in (-1, 0, 1, 2) for j in (-1, 0, 1, 2)]
    def f(v):
        return -pl.C(np.array([v[0]]), np.array([v[1]]), L)[0][0]
    cons = [{'type': 'ineq', 'fun': (lambda v, i=i, j=j: pl.Q(v[0] - i, v[1] - j) + L * L - dmin)}
            for (i, j) in near]
    if D is not None:
        cons.append({'type': 'ineq', 'fun': lambda v: 4 * pl.sz(v[0], v[1]) - D})
    tried = []
    for k in order:
        if len(tried) >= nref:
            break
        p0 = (X[k], Y[k])
        if any(abs(p0[0] - t[0]) + abs(p0[1] - t[1]) < 0.1 for t in tried):
            continue
        tried.append(p0)
        r = minimize(f, p0, method='SLSQP', bounds=[(0, 1), (0, 1)], constraints=cons,
                     options={'ftol': 1e-12, 'maxiter': 100})
        v = r.x
        v1, md = pl.C(np.array([v[0]]), np.array([v[1]]), L)
        ok = md[0] >= dmin - 1e-12 and (D is None or 4 * pl.sz(v[0], v[1]) >= D - 1e-12)
        if ok and v1[0] > best[0]:
            best = (v1[0], (v[0], v[1]))
    if D is not None and D > 0:
        # the restricted maximum may sit on the ellipse 4 s_z = D: sample it and refine the angle
        r0 = np.sqrt(D) / 2
        ux = np.sqrt(pl.a); vx = pl.m / ux; vy = np.sqrt(pl.b - vx * vx)
        def pt(th):
            Xc, Yc = r0 * np.cos(th), r0 * np.sin(th)
            yy = Yc / vy; xx = (Xc - yy * vx) / ux
            return xx + 0.5, yy + 0.5
        th = np.linspace(0, 2 * np.pi, 721)[:-1]
        xx, yy = pt(th)
        ins = (xx >= 0) & (xx <= 1) & (yy >= 0) & (yy <= 1)
        if ins.any():
            v1, md = pl.C(xx, yy, L)
            ok = ins & (md >= dmin)
            if ok.any():
                k = np.argmax(np.where(ok, v1, -np.inf))
                def g1(t):
                    x1, y1 = pt(np.array([t]))
                    vv, mm = pl.C(x1, y1, L)
                    if not (0 <= x1[0] <= 1 and 0 <= y1[0] <= 1) or mm[0] < dmin:
                        return 1e9
                    return -vv[0]
                from scipy.optimize import minimize_scalar
                rr = minimize_scalar(g1, bounds=(th[k] - 0.01, th[k] + 0.01), method='bounded',
                                     options={'xatol': 1e-10})
                cand = max(v1[k], -rr.fun)
                if cand > best[0]:
                    t = rr.x if -rr.fun >= v1[k] else th[k]
                    x1, y1 = pt(np.array([t]))
                    best = (cand, (x1[0], y1[0]))
    return best


def far_max(pl, L, ng=24):
    g = np.arange(ng) / ng
    X, Y = np.meshgrid(g, g, indexing='ij')
    val, _ = pl.C(X.ravel(), Y.ravel(), L)
    k = np.argmax(val)
    f = lambda v: -pl.C(np.array([v[0]]), np.array([v[1]]), L)[0][0]
    r = minimize(f, (X.ravel()[k], Y.ravel()[k]), method='Nelder-Mead',
                 options={'xatol': 1e-6, 'fatol': 1e-12})
    return max(val[k], -r.fun)


def bai_R(L, b, AP):
    i = int(np.floor(32 * L * L / b))
    i = min(max(i, 16), 256)
    x = 2 * np.pi * np.sqrt(i / 32)
    f = np.exp(-x) * np.sqrt(np.pi / 8) * x**1.5 * (1 + 15 / (8 * x) + 105 / (128 * x * x))
    return np.pi * (1 + 8 * f / (1 - 6 * np.exp(-x))) / (AP * L**4)


def feasible(G):
    a, b, m, h, hp = G
    if not (0.72 <= a <= b <= 2 and 0 <= m <= a / 2 and 0 <= h <= 0.54 and h <= hp <= 1.30):
        return False
    rho = a * b * (a + b - 2 * m) / (4 * (a * b - m * m))
    H = h + hp
    return h * h + rho >= 0.72 and H * H >= b - rho


def evaluate(G, detail=False):
    a, b, m, h, hp = G
    pl = Plane(a, b, m)
    H = h + hp
    D = max(0.0, b - H * H)
    C0 = pl.C0()
    Mh = layer_max(pl, h, 0.72); MhD = layer_max(pl, h, 0.72, D)
    Mk = layer_max(pl, hp, 0.72); MkD = layer_max(pl, hp, 0.72, D)
    MH = layer_max(pl, H, b)
    near1 = MhD[0] + Mk[0]; near2 = Mh[0] + MkD[0]
    near = max(near1, near2)
    if not np.isfinite(near) or not np.isfinite(MH[0]):
        return (-np.inf, -np.inf, None) if detail else (-np.inf, -np.inf)
    far = 0.0
    nmax = 8
    for n in range(1, nmax + 1):
        far += far_max(pl, n * H + h) + far_max(pl, n * H + hp)
    for n in range(2, nmax + 2):
        far += 2 * far_max(pl, n * H)
    # remaining layers: attractive continuum pi/(AP L^4), summed by integral (numerical only)
    for n in range(nmax + 1, 60):
        far += np.pi / pl.AP * ((n * H + h) ** -4 + (n * H + hp) ** -4 + 2 * ((n + 1) * H) ** -4)
    tailB = 0.0
    for n in range(1, 6):
        tailB += bai_R(n * H + h, b, pl.AP) + bai_R(n * H + hp, b, pl.AP)
    for n in range(2, 7):
        tailB += 2 * bai_R(n * H, b, pl.AP)
    tailB += 10 * bai_R(6 * H, b, pl.AP)
    base = C0 + near + 2 * MH[0]
    Ms, MB = base + far, base + tailB
    if detail:
        info = dict(G=list(G), D=D, C0=C0, Mh=Mh, MhD=MhD, Mhp=Mk, MhpD=MkD, MH=MH,
                    choice=1 if near1 >= near2 else 2, far=far, tailB=tailB, Mstar=Ms, MB=MB)
        return Ms, MB, info
    return Ms, MB


LO = np.array([0.72, 0.72, 0.0, 0.0, 0.0])
HI = np.array([2.0, 2.0, 1.0, 0.54, 1.30])


def obj(G, which=0):
    if not feasible(G):
        return 50.0
    r = evaluate(G)
    v = r[which]
    return -v if np.isfinite(v) else 40.0


def sharp_near(G, nt=41):
    """near pair under the sharper (valid) coupling |d_p| + |d_q| >= sqrt(D), d = deviation from
    the cell centre: max over t in [0, sqrt D] of M_{|d|>=t}(h) + M_{|d|>=sqrtD-t}(h')."""
    a, b, m, h, hp = G
    pl = Plane(a, b, m)
    H = h + hp
    D = max(0.0, b - H * H)
    ts = np.linspace(0, np.sqrt(D), nt)
    ph = [layer_max(pl, h, 0.72, 4 * t * t)[0] for t in ts]
    pk = [layer_max(pl, hp, 0.72, 4 * t * t)[0] for t in ts]
    best = max(ph[i] + pk[nt - 1 - i] for i in range(nt))
    bai = max(layer_max(pl, h, 0.72, D)[0] + layer_max(pl, hp, 0.72)[0],
              layer_max(pl, h, 0.72)[0] + layer_max(pl, hp, 0.72, D)[0])
    return bai, best


def _ev(G, which=0):
    return evaluate(G)[which] if feasible(G) else -np.inf


def _nm(G, which=0):
    r = minimize(obj, G, args=(which,), method='Nelder-Mead',
                 options={'xatol': 1e-6, 'fatol': 1e-8, 'maxfev': 600})
    return -r.fun, list(r.x)


def multistart(nsamp, nw, nloc, which=0):
    """Sobol sample of the outer box, then Nelder-Mead from the best points of distinct basins.
    which = 0 maximises Mstar, which = 1 maximises MB."""
    from scipy.stats import qmc
    from multiprocessing import Pool
    from functools import partial
    X = LO + (HI - LO) * qmc.Sobol(5, seed=7).random(nsamp)
    X = [x for x in X if feasible(x)]
    print('multistart which=%d' % which)
    with Pool(nw) as P:
        vals = P.map(partial(_ev, which=which), X, chunksize=8)
        order = np.argsort(vals)[::-1]
        picks = []
        for k in order:
            if not np.isfinite(vals[k]):
                break
            if all(np.max(np.abs((X[k] - X[j]) / (HI - LO))) > 0.08 for j in picks):
                picks.append(k)
            if len(picks) >= nloc:
                break
        print('feasible samples %d, finite %d' % (len(X), int(np.isfinite(vals).sum())))
        res = P.map(partial(_nm, which=which), [X[k] for k in picks])
    for k, (v, g) in sorted(zip(picks, res), key=lambda t: -t[1][0]):
        print('start %.4f %s -> %.6f at %s' % (vals[k], list(np.round(X[k], 4)), v, list(np.round(g, 6))))


def main():
    cmd = sys.argv[1]
    if cmd == 'ms':
        multistart(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
                   int(sys.argv[5]) if len(sys.argv) > 5 else 0)
    if cmd == 'sharp':
        G = [float(t) for t in sys.argv[2:7]]
        bai, best = sharp_near(G)
        print('near pair: text coupling %.6f   sharper coupling %.6f   difference %.6f' % (bai, best, bai - best))
    if cmd == 'eval':
        G = [float(t) for t in sys.argv[2:7]]
        print('feasible', feasible(G))
        Ms, MB, info = evaluate(G, detail=True)
        print(json.dumps(info, default=lambda o: [float(t) for t in o] if isinstance(o, tuple) else float(o), indent=1))
    elif cmd == 'de':
        seed, nw, it = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        which = int(sys.argv[5]) if len(sys.argv) > 5 else 0
        t0 = time.time()
        r = differential_evolution(obj, list(zip(LO, HI)), args=(which,), seed=seed, workers=nw,
                                   updating='deferred', maxiter=it, popsize=20, tol=1e-9,
                                   polish=False, init='sobol')
        print('DE which=%d seed=%d best=%.6f at %s  nfev=%d  %.0fs' % (which, seed, -r.fun, list(np.round(r.x, 6)), r.nfev, time.time() - t0))
        # local polish with Nelder-Mead (objective is a max of smooth pieces)
        r2 = minimize(obj, r.x, args=(which,), method='Nelder-Mead',
                      options={'xatol': 1e-6, 'fatol': 1e-8, 'maxfev': 3000})
        print('NM best=%.6f at %s' % (-r2.fun, list(np.round(r2.x, 7))))
        Ms, MB, info = evaluate(r2.x, detail=True)
        print(json.dumps(info, default=lambda o: [float(t) for t in o] if isinstance(o, tuple) else float(o)))


if __name__ == '__main__':
    main()
