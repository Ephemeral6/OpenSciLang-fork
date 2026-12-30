"""Two-point dual LP for V(r) = r^-12 - 2 r^-6 in R^3 (numerical search only; proof = verify.py / check513.py).

Same measure family and output format as lp_ipm.py of record 20261227-031208-gavinnull-13c8:
  mu = delta_0 + nu - (D/4pi) 1_{|x|<R} dx,  nu = sum_i w_i sigma_{r_i} + sum_j a_j rho_j,
  rho_j = radial density 2r/h on [b_j - h, b_j],
  G(k) = sum w_i sinc(k r_i) + sum a_j 4 sin(k p_j) sin(k h/2)/(h k^2) - D (sin kR - kR cos kR)/k^3,
  minimise E = (1/2)[ int V dnu + D int_R^inf t^2 V dt ]  s.t. G(k) >= -1 on rows;  w, a, D >= 0.
Differences to lp_ipm.py: the constraint matrix is built in row chunks, the normal matrix is accumulated
chunk-wise (no second m x n copy), rows can be coarse because every round adds the local minima of G found
on a fine grid (cutting planes), and timings are logged.

usage: python lp2.py R h out.json [--rows SPEC] [--shells r0:r1:dr] [--rmin RMIN] [--refine N]
"""
import argparse, ctypes, json, sys, time
if sys.platform.startswith('linux'):
    ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)   # PR_SET_THP_DISABLE: page faults were very slow on the shared server
import numpy as np
from scipy.linalg import cho_factor, cho_solve

ap = argparse.ArgumentParser()
ap.add_argument('R', type=float); ap.add_argument('h', type=float); ap.add_argument('out')
ap.add_argument('--rows', default='45:0.002,200:0.008,1600:0.04')
ap.add_argument('--shells', default='0.95:1.0:0.0005')
ap.add_argument('--rmin', type=float, default=0.87)
ap.add_argument('--refine', type=int, default=6)
ap.add_argument('--fine', type=float, default=0.0002)
ap.add_argument('--tol', type=float, default=1e-11)
ap.add_argument('--near', type=float, default=1e-5, help='refine local minima with G < -1 + near')
ap.add_argument('--pw', type=float, default=0.003, help='half width of the row patch around a minimum')
ap.add_argument('--pd', type=float, default=0.00025, help='row spacing inside a patch')
args = ap.parse_args()
R, H = args.R, args.h
t0 = time.time()
def log(*a): print(f'[{time.time()-t0:7.1f}s]', *a, flush=True)

def V(r): return r**-12 - 2*r**-6
def Phi(r): return -r**-10/5 + r**-4                      # Phi' = 2 r V
TAIL = R**-9/9 - 2*R**-3/3                                 # int_R^inf t^2 V dt
nb = int(round((R - args.rmin)/H))
bj = np.round(R - H*np.arange(nb)[::-1], 9)                # ramp right ends, last one = R
pj = bj - H/2
s0, s1, ds = map(float, args.shells.split(':'))
rs = np.round(np.arange(s0, s1 + 1e-12, ds), 9)
cost = np.concatenate([[TAIL/2], (Phi(bj) - Phi(bj - H))/H/2, V(rs)/2])
n = len(cost)

def basis(k):
    """rows k (k > 0), columns (D, ramps, shells): contribution to G(k) per unit coefficient."""
    k = np.asarray(k, float)[:, None]
    x = k*R
    small = x < 0.05
    xs = np.where(small, 1.0, x)
    ball = np.where(small, R**3*(1/3 - x**2/30 + x**4/840), (np.sin(xs) - xs*np.cos(xs))/np.where(small, 1.0, k)**3)
    ramp = (4/H)*np.sin(k*pj)*(np.sin(k*H/2)/k**2)
    shell = np.sinc(k*rs/np.pi)
    return np.hstack([-ball, ramp, shell])

def Gval(k, x, chunk=4000):
    out = np.empty(len(k)); nz = np.flatnonzero(x)
    for i in range(0, len(k), chunk):
        out[i:i+chunk] = basis(k[i:i+chunk])[:, nz] @ x[nz]
    return out

def build(krows, scale):
    A = np.empty((len(krows), n))
    for i in range(0, len(krows), 4000):
        A[i:i+4000] = -basis(krows[i:i+4000])/scale
    return A

def ipm(A, c, b, tol, maxit=150):
    """min c'x s.t. A x <= b, x >= 0 (dense Mehrotra predictor-corrector, as in lp_ipm.py)."""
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
            bestx = x.copy(); stall = 99
        if it % 5 == 0 or q < tol or stall >= 6:
            log(f'  ipm {it:3d} pobj {pobj:.12f} dobj {dobj:.12f} gap {gap:.1e} rp {rel_p:.1e} rd {rel_d:.1e}')
        if q < tol or stall >= 6: break
        W = z/s; sw = np.sqrt(W)
        N = np.zeros((n, n))
        for i in range(0, m, 8000):
            B = A[i:i+8000]*sw[i:i+8000, None]; N += B.T @ B
        N[np.diag_indices(n)] += v/x
        try: F = cho_factor(N)
        except np.linalg.LinAlgError:
            N[np.diag_indices(n)] += 1e-12*np.trace(N)/n; F = cho_factor(N)
        def step(rs_, rx_):
            dx = cho_solve(F, -rd - A.T @ (W*rp + rs_/s) + rx_/x)
            dz = W*(A @ dx + rp) + rs_/s
            return dx, (rs_ - s*dz)/z, dz, (rx_ - v*dx)/x
        def maxstep(u, du):
            neg = du < 0
            return min(1.0, np.min(-u[neg]/du[neg])) if neg.any() else 1.0
        dx, ds_, dz, dv = step(-s*z, -x*v)
        ap_ = min(maxstep(s, ds_), maxstep(x, dx)); ad_ = min(maxstep(z, dz), maxstep(v, dv))
        mu_aff = ((s + ap_*ds_) @ (z + ad_*dz) + (x + ap_*dx) @ (v + ad_*dv))/(m + n)
        sig = (mu_aff/mu)**3
        dx, ds_, dz, dv = step(-s*z + sig*mu - ds_*dz, -x*v + sig*mu - dx*dv)
        ap_ = min(1.0, 0.995*min(maxstep(s, ds_), maxstep(x, dx))); ad_ = min(1.0, 0.995*min(maxstep(z, dz), maxstep(v, dv)))
        x += ap_*dx; s += ap_*ds_; z += ad_*dz; v += ad_*dv
        if it == 0: log(f'  first iteration done (m={m}, n={n})')
    log(f'  ipm stop at {it}, best max(gap, rp, rd) = {bestq:.1e}')
    return bestx, it

kk = []; kp = 0.0
for part in args.rows.split(','):
    K, dk = map(float, part.split(':')); kk.append(np.arange(kp, K, dk)); kp = K
krows = np.concatenate(kk); krows = krows[krows > 0]
KMAX = kp
log(f'R {R} h {H} ramps {nb} shells {len(rs)} columns {n} rows {len(krows)}')
probe = np.concatenate([np.linspace(1e-3, 45, 20000), np.linspace(45, KMAX, 20000)])
scale = np.maximum(np.abs(basis(probe)).max(axis=0), 1e-3)
kf = np.concatenate([np.arange(args.fine, min(100, KMAX), args.fine), np.arange(min(100, KMAX), KMAX, 0.001)])

best = None
for rnd in range(args.refine + 1):
    A = build(krows, scale); log(f'round {rnd}: matrix {A.shape} built')
    xs, its = ipm(A, cost/scale, np.ones(len(krows)), args.tol)
    del A
    x = xs/scale
    x[x < 1e-14*np.max(x)] = 0.0
    E = float(cost @ x)
    g = Gval(kf, x)
    i = np.flatnonzero((g[1:-1] <= g[:-2]) & (g[1:-1] <= g[2:])) + 1
    i = i[g[i] < -1 + args.near]
    newk = []
    gr = (np.sqrt(5) - 1)/2
    for j in i:
        a, b = kf[j-1], kf[j+1]
        for _ in range(40):
            m1, m2 = b - gr*(b - a), a + gr*(b - a)
            if Gval(np.array([m1]), x)[0] < Gval(np.array([m2]), x)[0]: b = m2
            else: a = m1
        newk.append((a+b)/2)
    newk = np.array(newk)
    gmin = min(g.min(), Gval(newk, x).min() if len(newk) else 0.0)
    viol = max(0.0, -1 - gmin)
    Ecert = E/(1 + viol)
    log(f'round {rnd}: ipm its {its} E {E:.10f} min G {gmin:.12f} viol {viol:.2e} E/(1+viol) {Ecert:.10f} '
        f'D {x[0]:.8f} ramps>0 {(x[1:1+nb]>0).sum()} shells>0 {(x[1+nb:]>0).sum()} new rows {len(newk)}')
    if best is None or Ecert < best['Ecert']:
        a_r = x[1:1+nb]; w_s = x[1+nb:]
        best = dict(R=R, h=H, rows=args.rows, round=rnd, E=E, Ecert=Ecert, viol=viol, D=float(x[0]),
                    ramp_ends=[float(t) for t in bj[a_r > 0]], ramp_coef=[float(t) for t in a_r[a_r > 0]],
                    radii=[float(t) for t in rs[w_s > 0]], weights=[float(t) for t in w_s[w_s > 0]])
        json.dump(best, open(args.out, 'w'), indent=0)
    if viol < 1e-9 or len(newk) == 0: break
    # dense patch of rows around every near-tight local minimum (the contact set is stable between rounds)
    patch = (newk[:, None] + np.arange(-args.pw, args.pw + 1e-12, args.pd)[None, :]).ravel()
    krows = np.unique(np.round(np.concatenate([krows, newk, patch[patch > 0]]), 7))
log('best', best['Ecert'], 'round', best['round'])
