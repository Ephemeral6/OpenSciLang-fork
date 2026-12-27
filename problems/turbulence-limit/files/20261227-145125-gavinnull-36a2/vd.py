"""Independent recomputation for the turbulence-limit drift analysis (vdcfbdc).
Usage: python vd.py ROME_DIR Y_DIR
"""
import sys, itertools
import numpy as np
from scipy.optimize import linprog, minimize

ROME, YD = sys.argv[1], sys.argv[2]
RN = ['B', 'C', 'D', 'E', 'F', 'G']
RFILE = [500, 1140, 2000, 3000, 6000, 12000]
RRE = [495.6, 1132.2, 1972.0, 3026.8, 6006.4, 12054.5]   # README case table
YN = ['Y549', 'Y998', 'Y2001', 'Y5197']
YFILE = ['550', '1K', '2K', '5K']
YRE = [549.0, 998.0, 2001.0, 5197.0]                    # Yao et al. 2023 table 1 (as cited)
LO, HI = 5.0, 40.0

def num(path, comment):
    rows = []
    for ln in open(path, encoding='utf-8', errors='replace'):
        s = ln.strip()
        if not s or s.startswith(comment):
            continue
        rows.append([float(t) for t in s.split()])
    return np.array(rows)

cases = {}
for n, f, re_ in zip(RN, RFILE, RRE):
    a = num(f'{ROME}/Pipe_profiles_Retau{f}.dat', '%')
    y, v = a[:, 0], a[:, 3]
    cases[n] = dict(y=y, v=v, s=0.006 * v, re=re_, ser='R')
for n, f, re_ in zip(YN, YFILE, YRE):
    a = num(f'{YD}/PIPE_Re{f}_RMS.dat', '#')
    b = num(f'{YD}/PIPE_Re{f}_RMS_stdev.dat', '#')
    assert a.shape[0] == b.shape[0] and np.max(np.abs(a[:, 0] - b[:, 0])) < 1e-5
    o = np.argsort(a[:, 2])
    cases[n] = dict(y=a[o, 2], v=a[o, 5], s=b[o, 5], re=re_, ser='Y', raw=a[o])
    print(n, 'rows', a.shape[0], 'Re from y+/(1-r):',
          np.median(a[1:, 2] / a[1:, 1]))

def vertex(x, z):
    """height of parabola vertex through (x0,z0),(x1,z1),(x2,z2), middle highest"""
    h1, h2 = x[1] - x[0], x[2] - x[1]
    u, w = z[0] - z[1], z[2] - z[1]
    den = h1 * h2 * (h1 + h2)
    A = (u * h2 + w * h1) / den
    B = (w * h1 ** 2 - u * h2 ** 2) / den
    if A >= -1e-300:
        return z[1]
    return z[1] - B * B / (4 * A)

def win(c):
    return np.where((c['y'] >= LO) & (c['y'] <= HI))[0]

def peak3(c):
    idx = win(c)
    i = idx[np.argmax(c['v'][idx])]
    return vertex(c['y'][i - 1:i + 2], c['v'][i - 1:i + 2]), i

_cache = {}
def interval(c, q):
    key = (id(c), q)
    if key not in _cache:
        _cache[key] = _interval(c, q)
    return _cache[key]

def _interval(c, q):
    """exact range of three-point peak height when each point in window may move within v+-q s"""
    y, v, s = c['y'], c['v'], c['s']
    idx = win(c)
    lo, up = v - q * s, v + q * s
    allL, allU, ncand = np.inf, -np.inf, 0
    pieces = []
    for i in idx:
        others = [j for j in idx if abs(j - i) > 1]
        M = max(lo[j] for j in others) if others else -np.inf
        nb = [lo[j] for j in (i - 1, i + 1) if j in idx]
        if up[i] < M or (nb and up[i] < max(nb)):
            continue
        ncand += 1
        x = y[i - 1:i + 2]
        # constraints G z <= h on z=(z-, z0, z+)
        G, h = [], []
        for k in range(3):
            e = np.zeros(3); e[k] = 1
            G.append(e.copy()); h.append(up[i - 1 + k])
            G.append(-e); h.append(-lo[i - 1 + k])
        for k in (0, 2):
            if (i - 1 + k) in idx:
                e = np.zeros(3); e[k] = 1; e[1] = -1
                G.append(e); h.append(0.0)
        if np.isfinite(M):
            e = np.zeros(3); e[1] = -1
            G.append(e); h.append(-M)
        G, h = np.array(G), np.array(h)
        verts = []
        for tri in itertools.combinations(range(len(h)), 3):
            Gs = G[list(tri)]
            if abs(np.linalg.det(Gs)) < 1e-14:
                continue
            z = np.linalg.solve(Gs, h[list(tri)])
            if np.all(G @ z <= h + 1e-12):
                verts.append(z)
        hv = [vertex(x, z) for z in verts]
        hmax = max(hv)
        # convex minimisation: SLSQP from every vertex and the centroid
        cons = [{'type': 'ineq', 'fun': (lambda z, g=g, hh=hh: hh - g @ z),
                 'jac': (lambda z, g=g: -g)} for g, hh in zip(G, h)]
        starts = verts + [np.mean(verts, axis=0)]
        best = min(hv)
        for z0 in starts:
            r = minimize(lambda z: vertex(x, z), z0, constraints=cons, method='SLSQP',
                         options=dict(ftol=1e-15, maxiter=500))
            if np.all(G @ r.x <= h + 1e-10):
                best = min(best, vertex(x, r.x))
        pieces.append((best, hmax))
        allL, allU = min(allL, best), max(allU, hmax)
    # contiguity check
    pieces.sort()
    gaps = 0
    reach = pieces[0][1]
    for a, b in pieces[1:]:
        if a > reach + 1e-12:
            gaps += 1
        reach = max(reach, b)
    return allL, allU, ncand, gaps

P = {n: peak3(cases[n])[0] for n in cases}
print('\n== peaks (three-point) and grid-row s ==')
for n in RN + YN:
    pk, i = peak3(cases[n])
    print(f'{n:6s} y+grid={cases[n]["y"][i]:.3f} grid={cases[n]["v"][i]:.5f} P3={pk:.5f} s={cases[n]["s"][i]:.5f}')

# ---- hold-out predictions ----
xlog = lambda r: np.log(r)
xpow = lambda r: -np.asarray(r, float) ** -0.25
print('\n== B-E equal-weight fits ==')
Iobs = P['Y5197'] - np.mean([P['Y549'], P['Y998'], P['Y2001']])
print(f'I_Y obs = {Iobs:.5f}')
for name, xf in (('log', xlog), ('pow', xpow)):
    X = xf(np.array(RRE[:4]))
    A = np.vstack([np.ones(4), X]).T
    c0, c1 = np.linalg.lstsq(A, np.array([P[n] for n in RN[:4]]), rcond=None)[0]
    pr = lambda r: c0 + c1 * xf(r)
    py = [pr(r) for r in YRE]
    Ipred = py[3] - np.mean(py[:3])
    eF = P['F'] - pr(RRE[4]); eG = P['G'] - pr(RRE[5]); eY = Iobs - Ipred
    off = np.mean([P[n] - p for n, p in zip(YN[:3], py[:3])])
    print(f'{name}: a={c0:.5f} b={c1:.5f} Y5197pred={py[3]:.5f} abs.err={P["Y5197"]-py[3]:.5f} '
          f'Ipred={Ipred:.5f} eY={eY:+.5f} eF={eF:+.5f} eG={eG:+.5f} D={eG-eY:+.5f} Y5197_offset={py[3]+off:.5f}')

# ---- intervals at q=1 ----
print('\n== q=1 intervals ==')
for n in RN + YN:
    L, U, nc, g = interval(cases[n], 1.0)
    print(f'{n:6s} [{L:.7f}, {U:.7f}] candidates={nc} gaps={g}')

# ---- min K LP ----
def lp_setup(names, q, law, K=None, new=None):
    """variables: z_1..z_n, beta, K (if K None) [, zN]. b_i = z_i - beta x_i."""
    xf = xlog if law == 'log' else xpow
    ivs = [interval(cases[n], q)[:2] for n in names]
    n = len(names)
    nv = n + 2 + (1 if new else 0)
    iK, iB = n + 1, n
    bounds = [iv for iv in ivs] + [(0, None), (0, None)]
    if K is not None:
        bounds[iK] = (K, K)
    A, b = [], []
    def add_pair(i, j, xi, xj, ti, tj):
        # (z_j - beta xj) - (z_i - beta xi) <= K (tj-ti) and >= -K(tj-ti)
        for sgn in (1, -1):
            r = np.zeros(nv)
            r[j] += sgn; r[i] -= sgn
            r[iB] += -sgn * (xj - xi)
            r[iK] = -(tj - ti)
            A.append(r); b.append(0.0)
    for ser in ('R', 'Y'):
        sel = [k for k, nm in enumerate(names) if cases[nm]['ser'] == ser]
        sel.sort(key=lambda k: cases[names[k]]['re'])
        for i, j in zip(sel[:-1], sel[1:]):
            ri, rj = cases[names[i]]['re'], cases[names[j]]['re']
            add_pair(i, j, xf(ri), xf(rj), np.log2(ri), np.log2(rj))
    if new:
        bounds.append((None, None))
        g = names.index('G')
        add_pair(g, nv - 1, xf(RRE[5]), xf(new), np.log2(RRE[5]), np.log2(new))
    return np.array(A), np.array(b), bounds, nv

def minK(names, q, law):
    A, b, bounds, nv = lp_setup(names, q, law)
    c = np.zeros(nv); c[len(names) + 1] = 1
    r = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method='highs')
    return r.fun if r.status == 0 else np.nan

def feas0(names, q, law):
    A, b, bounds, nv = lp_setup(names, q, law, K=0.0)
    r = linprog(np.zeros(nv), A_ub=A, b_ub=b, bounds=bounds, method='highs')
    return r.status == 0

def minq(names, law):
    lo, hi = 0.0, 5.0
    if feas0(names, 0.0, law):
        return 0.0
    for _ in range(40):
        m = 0.5 * (lo + hi)
        if feas0(names, m, law):
            hi = m
        else:
            lo = m
    return hi

SETS = {'B-G,Y549-Y5197': RN + YN,
        'C-G,Y998-Y5197': RN[1:] + YN[1:],
        'D-G,Y2001-Y5197': RN[2:] + YN[2:]}
print('\n== min K and min q ==')
for lab, names in SETS.items():
    out = [lab]
    for q in (1.0, 2.0):
        out.append('q=%g: %.5f / %.5f' % (q, minK(names, q, 'log'), minK(names, q, 'pow')))
    out.append('minq: %.4f / %.4f' % (minq(names, 'log'), minq(names, 'pow')))
    print(' | '.join(out))

# analytic lower bound
iv = {n: interval(cases[n], 1.0)[:2] for n in ('E', 'G', 'Y998', 'Y2001')}
sY = (iv['Y2001'][0] - iv['Y998'][1]) / np.log2(2001 / 998)
sR = (iv['G'][1] - iv['E'][0]) / np.log2(12054.5 / 3026.8)
print(f'per-doubling Y998->Y2001 min {sY:.5f}, E->G max {sR:.5f}, half diff {(sY-sR)/2:.5f}')

# ---- extrapolation ----
print('\n== extrapolation C-G, Y998-Y5197, q=2 ==')
names = SETS['C-G,Y998-Y5197']
for tgt in (20000.0, 24000.0):
    for K in (0.0, 0.01):
        res = {}
        for law in ('log', 'pow'):
            A, b, bounds, nv = lp_setup(names, 2.0, law, K=K, new=tgt)
            c = np.zeros(nv); c[-1] = 1
            r1 = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method='highs')
            r2 = linprog(-c, A_ub=A, b_ub=b, bounds=bounds, method='highs')
            res[law] = (r1.fun, -r2.fun)
        print(f'Re={tgt:.0f} K={K}: log {res["log"][0]:.5f}-{res["log"][1]:.5f}  '
              f'pow {res["pow"][0]:.5f}-{res["pow"][1]:.5f}  gap {res["log"][0]-res["pow"][1]:+.5f}')

# ---- friction-velocity only, q=0, K=0 ----
def fric_feas(names, law, eta):
    xf = xlog if law == 'log' else xpow
    # intercept interval for case i: [P/(1+e)^2 - beta x((1+e)Re), P/(1-e)^2 - beta x((1-e)Re)]
    # need for all pairs i,j in same series: lower_i <= upper_j, linear in beta (beta>=0)
    A, b = [], []
    for ser in ('R', 'Y'):
        sel = [nm for nm in names if cases[nm]['ser'] == ser]
        for ni in sel:
            for nj in sel:
                Pi, Pj = P[ni], P[nj]
                ri, rj = cases[ni]['re'], cases[nj]['re']
                # Pi/(1+e)^2 - beta xf((1+e)ri) <= Pj/(1-e)^2 - beta xf((1-e)rj)
                coef = -xf((1 + eta) * ri) + xf((1 - eta) * rj)
                A.append([coef]); b.append(Pj / (1 - eta) ** 2 - Pi / (1 + eta) ** 2)
    r = linprog([0.0], A_ub=np.array(A), b_ub=np.array(b), bounds=[(0, None)], method='highs')
    return r.status == 0

print('\n== friction-only (q=0, K=0), C-G, Y998-Y5197 ==')
for law in ('log', 'pow'):
    lo, hi = 0.0, 0.05
    for _ in range(50):
        m = 0.5 * (lo + hi)
        if fric_feas(names, law, m):
            hi = m
        else:
            lo = m
    print(f'{law}: min eta = {100*hi:.4f} %')

# window check for friction scaling: grid-max point unchanged when y+ scaled by 1+-0.5%
for n in names:
    c = cases[n]
    for f in (0.995, 1.005):
        idx = np.where((c['y'] * f >= LO) & (c['y'] * f <= HI))[0]
        assert idx[np.argmax(c['v'][idx])] == peak3(c)[1]

# ---- Y998 anomaly ----
print('\n== |urut|/sqrt(urur utut) in window ==')
for n in YN:
    a = cases[n]['raw']
    m = (a[:, 2] >= LO) & (a[:, 2] <= HI)
    rr = np.abs(a[m, 6]) / np.sqrt(a[m, 3] * a[m, 4])
    print(f'{n}: npts={m.sum()} ratio {rr.min():.3f}-{rr.max():.3f}')
