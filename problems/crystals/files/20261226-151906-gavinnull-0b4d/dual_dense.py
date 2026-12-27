"""Dual LP for the two-point bound of V(r) = r^-12 - 2 r^-6 in R^3: shells (r <= SRMAX) + ramp densities,
dense frequency rows, interior point (numerical only; rounding and proof are make_cert.py / verify_dual.py).

nu = sum_i w_i sigma_{r_i} + sum_j a_j rho_j, rho_j = radial density 2r/h on [b_j - h, b_j].
G(k) = sum w_i sinc(k r_i) + sum a_j 2(cos k(b_j-h) - cos k b_j)/(h k^2) - D (sin kR - kR cos kR)/k^3.
minimise E = (1/2)[ int V dnu + D (R^-9/9 - 2R^-3/3) ]  s.t.  G(k) >= -1 on the rows.
Row generation adds violated local minima of G; column generation adds shells (r <= SRMAX) with negative
reduced cost.  Each iteration writes the solution with the best value E/(1+max violation) to out.json.
usage: python dual_dense.py R h SRMAX out.json ROWS ITERS [KEXT] [FORM]
  ROWS "K_a:dk_a,K_b:dk_b,...": rows with spacing dk_a on [0,K_a), dk_b on [K_a,K_b), ...
  KEXT: extra rows with spacing 0.05 on [last K, KEXT);  FORM: primal (default) or dual
e.g. python dual_dense.py 12 0.02 1.3 v12.json 60:0.002,150:0.02 1
"""
import json, sys, time
import numpy as np
import highspy

R = float(sys.argv[1]); H = float(sys.argv[2]); SRMAX = float(sys.argv[3]); out = sys.argv[4]
SPEC = sys.argv[5]; ITERS = int(sys.argv[6])
KEXT = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
FORM = sys.argv[8] if len(sys.argv) > 8 else 'primal'
RMIN = 0.85
t0 = time.time(); INF = highspy.kHighsInf

def V(r): return r**-12 - 2*r**-6
def Phi(r): return -r**-10/5 + r**-4          # d/dr Phi = 2 r V(r)
def sinc(x): return np.sinc(x/np.pi)
def ball(k):
    k = np.atleast_1d(np.asarray(k, float)); x = k*R
    o = np.empty_like(k); s = x < 1e-2
    xs = x[~s]; o[~s] = (np.sin(xs) - xs*np.cos(xs))/k[~s]**3
    xx = x[s]**2; o[s] = R**3*(1/3 - xx/30 + xx**2/840)
    return o
def ramp(k, b):
    k = np.atleast_1d(np.asarray(k, float))[:, None]; b = np.atleast_1d(b)[None, :]; a = b - H
    small = np.abs(k) < 1e-4; ks = np.where(small, 1.0, k)
    return np.where(small, (b**2 - a**2)/H - k**2*(b**4 - a**4)/(12*H), 2*(np.cos(ks*a) - np.cos(ks*b))/(H*ks**2))
TAIL = R**-9/9 - 2*R**-3/3
bj = np.round(np.arange(RMIN + H, R + 1e-9, H), 9)
cost_ramp = (Phi(bj) - Phi(bj - H))/H/2

def Gfun(k, r, w, a, D):
    k = np.atleast_1d(np.asarray(k, float)); res = np.empty_like(k); ia = a > 0
    for s in range(0, len(k), 4000):
        kk = k[s:s+4000]
        res[s:s+4000] = sinc(np.outer(kk, r)) @ w + ramp(kk, bj[ia]) @ a[ia] - D*ball(kk)
    return res
def local_minima(y): return np.where((y[1:-1] <= y[:-2]) & (y[1:-1] <= y[2:]))[0] + 1
def refine_min(f, a, b, it=60):
    g = (np.sqrt(5)-1)/2; c, d = b-g*(b-a), a+g*(b-a); fc, fd = f(c), f(d)
    for _ in range(it):
        if fc < fd: b, d, fd = d, c, fc; c = b-g*(b-a); fc = f(c)
        else: a, c, fc = c, d, fd; d = a+g*(b-a); fd = f(d)
    return (a+b)/2

def highs():
    h = highspy.Highs(); h.setOptionValue('output_flag', False); h.setOptionValue('threads', 1)
    h.setOptionValue('solver', 'ipm'); h.setOptionValue('run_crossover', 'off')
    h.setOptionValue('ipm_optimality_tolerance', 1e-11)
    h.setOptionValue('primal_feasibility_tolerance', 1e-10); h.setOptionValue('dual_feasibility_tolerance', 1e-10)
    return h

def solve(r, k):
    """min c'x s.t. A x <= 1, x >= 0 with columns (D, ramps, shells); returns E, x, row duals (>= 0)."""
    n = 1 + len(bj) + len(r); m = len(k)
    c = np.concatenate([[TAIL/2], cost_ramp, V(r)/2])
    h = highs()
    if FORM == 'primal':
        h.addCols(n, c, np.zeros(n), np.full(n, INF), 0, np.zeros(n, np.int32), np.array([], np.int32), np.array([]))
        for s in range(0, m, 3000):
            kk = k[s:s+3000]; mm = len(kk)
            A = np.hstack([ball(kk)[:, None], -ramp(kk, bj), -sinc(np.outer(kk, r))])
            h.addRows(mm, np.full(mm, -INF), np.ones(mm), mm*n, np.arange(0, mm*n, n, dtype=np.int32),
                      np.tile(np.arange(n, dtype=np.int32), mm), A.ravel())
            del A
        h.run(); sol = h.getSolution()
        x = np.array(sol.col_value); y = np.array(sol.row_dual)
    else:   # LP dual: min 1'y s.t. -A'y <= c, y >= 0; x = -(row duals)
        h.addCols(m, np.ones(m), np.zeros(m), np.full(m, INF), 0, np.zeros(m, np.int32), np.array([], np.int32), np.array([]))
        At = np.vstack([ball(k)[None, :], -ramp(k, bj).T, -sinc(np.outer(r, k))])
        h.addRows(n, np.full(n, -INF), c, n*m, np.arange(0, n*m, m, dtype=np.int32),
                  np.tile(np.arange(m, dtype=np.int32), n), (-At).ravel())
        del At
        h.run(); sol = h.getSolution()
        y = np.array(sol.col_value); x = -np.array(sol.row_dual)
        if x.sum() < 0: x = -x
    if y.sum() < 0: y = -y
    E = float(c @ x)
    print('  LP', h.modelStatusToString(h.getModelStatus()), f'E {E:.11f}  {time.time()-t0:.0f}s', flush=True)
    return E, x, y

r = np.round(np.arange(RMIN, SRMAX + 1e-9, 0.002), 9)
k = []; kprev = 0.0
for part in SPEC.split(','):
    kk, dd = map(float, part.split(':')); k.append(np.arange(kprev, kk, dd)); kprev = kk
if KEXT > kprev: k.append(np.arange(kprev, KEXT, 0.05))
k = np.concatenate(k)
best = None; hist = []
for it in range(ITERS):
    E, x, y = solve(r, k)
    D = x[0]; a = np.maximum(x[1:1+len(bj)], 0); w = np.maximum(x[1+len(bj):], 0)
    a[a < 1e-13] = 0; act = w > 1e-13; rr, ww = r[act], w[act]
    S1, S2 = np.sum(ww/rr), 4*np.sum(a)/H          # same tail bound as verify_dual.py
    kt = np.arange(10.0, 5000.0, 1.0)
    K = float(kt[np.argmax(S1/kt + S2/kt**2 + D*(1 + kt*R)/kt**3 < 0.995)]) + 5
    kf = np.arange(0, K, 0.002); gf = Gfun(kf, rr, ww, a, D)
    f = lambda t: Gfun(t, rr, ww, a, D)[0]
    near = [i for i in local_minima(gf) if gf[i] < -1 + 1e-4]
    kmins = np.array([refine_min(f, kf[i-1], kf[i+1]) for i in near] + [0.0])
    gmins = Gfun(kmins, rr, ww, a, D)
    viol = min(gmins.min(), gf.min()) + 1
    Ecert = E/(1 + max(0.0, -viol))
    yk = y > 1e-15
    dfun = lambda s: V(s)/2 - sinc(np.outer(np.atleast_1d(s), k[yk])) @ y[yk]
    rf = np.arange(RMIN, SRMAX, 0.0002)
    dr = dfun(rf)
    cand = [refine_min(lambda s: dfun(s)[0], rf[i-1], rf[i+1]) for i in local_minima(dr) if dr[i] < -1e-9]
    print(f'it {it} E {E:.11f} rows {len(k)} shells {act.sum()} ramps {(a>0).sum()} D {D:.7f} K {K:.0f} '
          f'viol {viol:+.2e} at {kmins[np.argmin(gmins)]:.3f} Ecert {Ecert:.9f} dmin {dr.min():+.2e} newr {len(cand)} t {time.time()-t0:.0f}s', flush=True)
    hist.append(dict(it=it, E=E, viol=float(viol), Ecert=Ecert))
    if best is None or Ecert < best['Ecert']:
        best = dict(R=R, h=H, srmax=SRMAX, rows=SPEC, E=E, Ecert=Ecert, it=it, D=float(D), radii=[float(v) for v in rr],
                    weights=[float(v) for v in ww], ramp_ends=[float(v) for v in bj[a > 0]],
                    ramp_coef=[float(v) for v in a[a > 0]], viol=float(viol), K=K, hist=hist)
        json.dump(best, open(out, 'w'), indent=1)
    newk = [t for t, g in zip(kmins, gmins) if g < -1 + 1e-5]
    if it == 0 and K > k.max(): newk += list(np.arange(k.max(), K, 0.02))
    k = np.sort(np.concatenate([k, newk]))
    cand = [c for c in cand if np.min(np.abs(r - c)) > 1e-7]
    if cand: r = np.sort(np.concatenate([r, cand]))
print('best Ecert', best['Ecert'], 'it', best['it'])
