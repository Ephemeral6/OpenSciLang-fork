"""Two-point dual LP for V(r) = r^-12 - 2 r^-6 in R^3, solved with a dense primal-dual interior point
method (Mehrotra predictor-corrector).  Numerical only; rounding and proof are in make_cert.py / verify.py.

Dual measure  mu = delta_0 + nu - (D/4pi) 1_{|x|<R} dx,  nu = sum_i w_i sigma_{r_i} + sum_j a_j rho_j,
rho_j = radial density 2r/h on [b_j - h, b_j]  (1-D projection = clamp((b_j-|u|)/h, 0, 1)).
G(k) = sum w_i sinc(k r_i) + sum a_j 2(cos k(b_j-h) - cos k b_j)/(h k^2) - D (sin kR - kR cos kR)/k^3
minimise E = (1/2)[ int V dnu + D int_R^inf t^2 V dt ]   s.t.  G(k) >= -1 on the rows, w, a, D >= 0.

usage: python lp_ipm.py R h out.json [--rows SPEC] [--shells r0:r1:dr] [--rmin RMIN] [--refine N]
  SPEC "K1:dk1,K2:dk2,...": rows with spacing dk1 on [0,K1), dk2 on [K1,K2), ...
"""
import argparse, json, time
import numpy as np
from scipy.linalg import cho_factor, cho_solve

ap = argparse.ArgumentParser()
ap.add_argument('R', type=float); ap.add_argument('h', type=float); ap.add_argument('out')
ap.add_argument('--rows', default='80:0.001,200:0.005,600:0.02')
ap.add_argument('--shells', default='0.90:1.10:0.001')
ap.add_argument('--rmin', type=float, default=0.87)
ap.add_argument('--refine', type=int, default=3)
ap.add_argument('--fine', type=float, default=0.0002)
args = ap.parse_args()
R, H = args.R, args.h
t0 = time.time()
def log(*a): print(f'[{time.time()-t0:7.1f}s]', *a, flush=True)

def V(r): return r**-12 - 2*r**-6
def Phi(r): return -r**-10/5 + r**-4                      # Phi' = 2 r V
TAIL = R**-9/9 - 2*R**-3/3                                 # int_R^inf t^2 V dt
nb = int(round((R - args.rmin)/H))
bj = np.round(R - H*np.arange(nb)[::-1], 9)                # ramp right ends, last one = R
s0, s1, ds = map(float, args.shells.split(':'))
rs = np.round(np.arange(s0, s1 + 1e-12, ds), 9)
cost = np.concatenate([[TAIL/2], (Phi(bj) - Phi(bj - H))/H/2, V(rs)/2])

def basis(k):
    """rows k, columns (D, ramps, shells): contribution to G(k) per unit coefficient."""
    k = np.asarray(k, float)[:, None]
    x0 = k*R; small = x0 < 0.05; ks = np.where(small, 1.0, k); x = ks*R; xx = x0**2
    ball = np.where(small, R**3*(1/3 - xx/30 + xx**2/840 - xx**3/45360), (np.sin(x) - x*np.cos(x))/ks**3)
    a = bj - H
    kz = np.where(k == 0, 1.0, k)    # 2(cos ka - cos kb)/(h k^2) = 4 sin(k(a+b)/2) sin(kh/2)/(h k^2)
    ramp = np.where(k == 0, (bj**2 - a**2)/H, 4*np.sin(kz*(a + bj)/2)*np.sin(kz*H/2)/(H*kz**2))
    shell = np.sinc(k*rs/np.pi)
    return np.hstack([-ball, ramp, shell])

def Gval(k, x, chunk=5000):
    out = np.empty(len(k))
    nz = np.flatnonzero(x)
    for i in range(0, len(k), chunk):
        out[i:i+chunk] = basis(k[i:i+chunk])[:, nz] @ x[nz]
    return out

def ipm(A, c, b, tol=1e-11, maxit=150):
    """min c'x  s.t.  A x <= b, x >= 0  (dense, Mehrotra predictor-corrector)."""
    m, n = A.shape
    x = np.ones(n); s = np.maximum(b - A @ x, 1.0); z = np.ones(m); v = np.ones(n)
    bestq, bestx, stall, hist = np.inf, x.copy(), 0, []
    for it in range(maxit):
        rd = c + A.T @ z - v; rp = A @ x + s - b
        mu = (s @ z + x @ v)/(m + n)
        pobj = c @ x; dobj = -b @ z
        gap = abs(pobj - dobj)/(1 + abs(pobj))
        rel_p = np.linalg.norm(rp, np.inf)/(1 + np.linalg.norm(b, np.inf))
        rel_d = np.linalg.norm(rd, np.inf)/(1 + np.linalg.norm(c, np.inf))
        q = max(gap, rel_p, rel_d)
        if q < bestq: bestq, bestx, stall = q, x.copy(), 0
        elif bestq < 1e-5: stall += 1
        hist.append(pobj)
        if len(hist) > 8 and rel_p < 1e-9 and max(hist[-8:]) - min(hist[-8:]) < 1e-11*abs(pobj):
            bestx = x.copy(); stall = 99      # primal objective has settled; the dual side only loses accuracy
        if it % 5 == 0 or q < tol or stall >= 6:
            log(f'  ipm {it:3d} pobj {pobj:.12f} dobj {dobj:.12f} gap {gap:.1e} rp {rel_p:.1e} rd {rel_d:.1e}')
        if q < tol or stall >= 6: break
        W = z/s
        AW = A*np.sqrt(W)[:, None]
        N = AW.T @ AW; del AW
        N[np.diag_indices(n)] += v/x
        try: F = cho_factor(N)
        except np.linalg.LinAlgError:
            N[np.diag_indices(n)] += 1e-12*np.trace(N)/n; F = cho_factor(N)
        def step(rs_, rx_):
            dx = cho_solve(F, -rd - A.T @ (W*rp + rs_/s) + rx_/x)
            dz = W*(A @ dx + rp) + rs_/s
            ds = (rs_ - s*dz)/z
            dv = (rx_ - v*dx)/x
            return dx, ds, dz, dv
        def maxstep(u, du):
            neg = du < 0
            return min(1.0, np.min(-u[neg]/du[neg])) if neg.any() else 1.0
        dx, ds, dz, dv = step(-s*z, -x*v)
        ap_ = min(maxstep(s, ds), maxstep(x, dx)); ad_ = min(maxstep(z, dz), maxstep(v, dv))
        mu_aff = ((s + ap_*ds) @ (z + ad_*dz) + (x + ap_*dx) @ (v + ad_*dv))/(m + n)
        sig = (mu_aff/mu)**3
        dx, ds, dz, dv = step(-s*z + sig*mu - ds*dz, -x*v + sig*mu - dx*dv)
        ap_ = 0.995*min(maxstep(s, ds), maxstep(x, dx)); ad_ = 0.995*min(maxstep(z, dz), maxstep(v, dv))
        ap_ = min(ap_, 1.0); ad_ = min(ad_, 1.0)
        x += ap_*dx; s += ap_*ds; z += ad_*dz; v += ad_*dv
    log(f'  ipm stop at {it}, best max(gap, rp, rd) = {bestq:.1e}')
    return bestx, z, it

kk = []; kp = 0.0
for part in args.rows.split(','):
    K, dk = map(float, part.split(':')); kk.append(np.arange(kp, K, dk)); kp = K
krows = np.concatenate(kk)
KMAX = kp
log(f'R {R} h {H} ramps {nb} shells {len(rs)} rows {len(krows)}')

best = None
for rnd in range(args.refine + 1):
    A = -basis(krows)
    scale = np.maximum(np.abs(A).max(axis=0), 1e-3)
    As = A/scale; cs = cost/scale
    xs, z, its = ipm(As, cs, np.ones(len(krows)))
    del As, A
    x = xs/scale
    x[x < 1e-14*np.max(x)] = 0.0
    E = float(cost @ x)
    # check on a fine grid and refine local minima
    kf = np.concatenate([np.arange(0, min(100, KMAX), args.fine), np.arange(min(100, KMAX), KMAX, 0.001)])
    g = Gval(kf, x)
    i = np.flatnonzero((g[1:-1] <= g[:-2]) & (g[1:-1] <= g[2:])) + 1
    i = i[g[i] < -1 + 1e-6]
    newk = []
    for j in i:
        a, b = kf[j-1], kf[j+1]
        for _ in range(50):
            m1, m2 = a + (b-a)/3, b - (b-a)/3
            if Gval(np.array([m1]), x)[0] < Gval(np.array([m2]), x)[0]: b = m2
            else: a = m1
        newk.append((a+b)/2)
    newk = np.array(newk)
    gmin = min(g.min(), Gval(newk, x).min() if len(newk) else 0.0)
    viol = max(0.0, -1 - gmin)
    Ecert = E/(1 + viol)
    tight = kf[i] if len(i) else np.array([])
    log(f'round {rnd}: ipm its {its} E {E:.10f} min G {gmin:.12f} viol {viol:.2e} E/(1+viol) {Ecert:.10f} '
        f'D {x[0]:.8f} ramps>0 {(x[1:1+nb]>0).sum()} shells>0 {(x[1+nb:]>0).sum()} '
        f'near-tight k in [{tight.min() if len(tight) else 0:.2f}, {tight.max() if len(tight) else 0:.2f}] ({len(tight)})')
    if best is None or Ecert < best['Ecert']:
        a_r = x[1:1+nb]; w_s = x[1+nb:]
        best = dict(R=R, h=H, rows=args.rows, round=rnd, E=E, Ecert=Ecert, viol=viol, D=float(x[0]),
                    ramp_ends=[float(t) for t in bj[a_r > 0]], ramp_coef=[float(t) for t in a_r[a_r > 0]],
                    radii=[float(t) for t in rs[w_s > 0]], weights=[float(t) for t in w_s[w_s > 0]])
        json.dump(best, open(args.out, 'w'), indent=0)
    if viol < 1e-9 or len(newk) == 0: break
    krows = np.sort(np.concatenate([krows, newk, newk + 1e-4, newk - 1e-4]))
log('best', best['Ecert'], 'round', best['round'])
