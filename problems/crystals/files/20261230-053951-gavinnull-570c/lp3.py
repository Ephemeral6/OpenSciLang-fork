"""Two-point dual LP for V(r) = r^-12 - 2 r^-6 in R^3 with damped oscillatory tails (numerical search only).

Measure family (record 20261230-031416-gavinnull-4ef6 / 13c8 plus tails):
  mu = delta_0 + nu + T - (D/4pi) 1_{|x|<R} dx,
  nu = sum_i w_i sigma_{r_i} + sum_j a_j rho_j,   rho_j = radial density 2r/h on [b_j - h, b_j]   (as in lp2.py),
  T  = sum_m c_m tau_m,  tau_m = radial density r exp(-eps_m (r - R)) sin(q_m r + phi_m) on r >= R,  c_m >= 0,
       phi in {0, 2pi/3, 4pi/3} so that any amplitude/phase is a nonnegative combination.
  Positivity of the radial density outside R:  D r^2 + sum c_m tau_m(r) >= 0  is implied by  sum c_m <= D R.
  G(k) = shells + ramps - D (sin kR - kR cos kR)/k^3 + sum c_m (1/(2k)) [J(k-q, -phi) - J(k+q, phi)],
  J(w, phi) = int_R^inf e^{-eps (r-R)} cos(w r + phi) dr = (eps cos(wR+phi) - w sin(wR+phi))/(eps^2 + w^2).
  minimise E = (1/2)[int V dnu + D int_R^inf t^2 V dt + sum c_m int V tau_m]  s.t. G >= -1 on rows.
usage: python lp3.py R h out.json --tails q0:q1:dq --eps e1,e2 [lp2 options]
"""
import argparse, ctypes, json, sys, time
if sys.platform.startswith('linux'):
    ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
import numpy as np
from scipy.linalg import cho_factor, cho_solve

ap = argparse.ArgumentParser()
ap.add_argument('R', type=float); ap.add_argument('h', type=float); ap.add_argument('out')
ap.add_argument('--rows', default='45:0.002,200:0.008,1600:0.04')
ap.add_argument('--shells', default='0.95:1.0:0.0005')
ap.add_argument('--rmin', type=float, default=0.87)
ap.add_argument('--tails', default='')
ap.add_argument('--eps', default='0.03')
ap.add_argument('--posrows', default='', help='Lr:dr  pointwise rows D + sum c e^{-eps(r-R)} sin(qr+phi)/r >= pmin*D on [R, R+Lr]; else sum c <= D R')
ap.add_argument('--pmin', type=float, default=0.05)
ap.add_argument('--refine', type=int, default=6)
ap.add_argument('--fine', type=float, default=0.0002)
ap.add_argument('--tol', type=float, default=1e-11)
ap.add_argument('--near', type=float, default=1e-5)
ap.add_argument('--pw', type=float, default=0.003)
ap.add_argument('--pd', type=float, default=0.00025)
args = ap.parse_args()
R, H = args.R, args.h
t0 = time.time()
def log(*a): print(f'[{time.time()-t0:7.1f}s]', *a, flush=True)

def V(r): return r**-12 - 2*r**-6
def Phi(r): return -r**-10/5 + r**-4
TAIL = R**-9/9 - 2*R**-3/3
nb = int(round((R - args.rmin)/H))
bj = np.round(R - H*np.arange(nb)[::-1], 9)
pj = bj - H/2
s0, s1, ds = map(float, args.shells.split(':'))
rs = np.round(np.arange(s0, s1 + 1e-12, ds), 9)
# tail columns
tq, te, tp = [], [], []
if args.tails:
    qs = []
    for part in args.tails.split(','):
        q0, q1, dq = map(float, part.split(':')); qs += list(np.round(np.arange(q0, q1 + 1e-12, dq), 9))
    for e in map(float, args.eps.split(',')):
        for q in sorted(set(qs)):
            for p in (0.0, 2*np.pi/3, 4*np.pi/3):
                tq.append(q); te.append(e); tp.append(p)
tq, te, tp = np.array(tq), np.array(te), np.array(tp)
nt = len(tq)
def tail_energy():
    """(1/2) int_R^inf V(r) r e^{-eps(r-R)} sin(q r + phi) dr by composite Simpson (|V r| < 1e-13 beyond R+300)."""
    out = np.zeros(nt)
    L = 300.0; n = int(L/0.004); n += n % 2
    r = R + np.linspace(0, L, n + 1); wS = np.ones(n + 1); wS[1:-1:2] = 4; wS[2:-1:2] = 2; wS *= (L/n)/3
    base = V(r)*r*wS
    for i in range(0, nt, 200):
        sl = slice(i, i + 200)
        f = np.exp(-te[sl, None]*(r[None, :] - R))*np.sin(tq[sl, None]*r[None, :] + tp[sl, None])
        out[sl] = 0.5*(f @ base)
    return out
cost = np.concatenate([[TAIL/2], (Phi(bj) - Phi(bj - H))/H/2, V(rs)/2, tail_energy()])
n = len(cost)
iT = 1 + nb + len(rs)

def J(w, phi, e):
    a = w*R + phi
    return (e*np.cos(a) - w*np.sin(a))/(e*e + w*w)

def basis(k):
    k = np.asarray(k, float)[:, None]
    x = k*R
    small = x < 0.05
    xs = np.where(small, 1.0, x)
    ball = np.where(small, R**3*(1/3 - x**2/30 + x**4/840), (np.sin(xs) - xs*np.cos(xs))/np.where(small, 1.0, k)**3)
    ramp = (4/H)*np.sin(k*pj)*(np.sin(k*H/2)/k**2)
    shell = np.sinc(k*rs/np.pi)
    cols = [-ball, ramp, shell]
    if nt:
        cols.append((J(k - tq, -tp, te) - J(k + tq, tp, te))/(2*k))
    return np.hstack(cols)

def Gval(k, x, chunk=2000):
    out = np.empty(len(k)); nz = np.flatnonzero(x)
    for i in range(0, len(k), chunk):
        out[i:i+chunk] = basis(k[i:i+chunk])[:, nz] @ x[nz]
    return out

if args.posrows:
    Lr, dr = map(float, args.posrows.split(':'))
    rpos = R + np.arange(0, Lr + 1e-12, dr)
    far = np.exp(-te*Lr)/(R + Lr)        # beyond R+Lr: D r^2 + tails >= r (D r - sum c e^{-eps(r-R)}) >= 0 if sum c far <= D
else:
    rpos = np.zeros(0)
npos = len(rpos) + 1 if nt else 0
def posmat():
    """rows P x <= b_pos for the real-space positivity of the radial density beyond R."""
    P = np.zeros((npos, n)); bp = np.zeros(npos)
    if not nt: return P, bp
    if len(rpos):
        P[:-1, 0] = -1.0
        P[:-1, iT:] = -np.exp(-te[None, :]*(rpos[:, None] - R))*np.sin(tq[None, :]*rpos[:, None] + tp[None, :])/rpos[:, None]
        bp[:-1] = 0.0
        P[:-1, 0] += args.pmin          # D (1 - pmin) + tails/r >= 0  <=>  -D + pmin D - tails/r <= 0
        P[-1, iT:] = far; P[-1, 0] = -1.0
    else:
        P[-1, iT:] = 1.0; P[-1, 0] = -R
    return P, bp

def build(krows, scale):
    m0 = len(krows)
    A = np.empty((m0 + npos, n))
    for i in range(0, m0, 2000):
        A[i:min(i+2000, m0)] = -basis(krows[i:i+2000])/scale
    if nt:
        P, bp = posmat(); A[m0:] = P/scale
    return A

def ipm(A, c, b, tol, maxit=150):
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
        if it % 10 == 0 or q < tol or stall >= 6:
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
    log(f'  ipm stop at {it}, best max(gap, rp, rd) = {bestq:.1e}')
    return bestx, it

kk = []; kp = 0.0
for part in args.rows.split(','):
    K, dk = map(float, part.split(':')); kk.append(np.arange(kp, K, dk)); kp = K
krows = np.concatenate(kk); krows = krows[krows > 0]
KMAX = kp
log(f'R {R} h {H} ramps {nb} shells {len(rs)} tails {nt} columns {n} rows {len(krows)}')
probe = np.concatenate([np.linspace(1e-3, 45, 20000), np.linspace(45, KMAX, 20000)])
scale = np.maximum(np.abs(np.vstack([basis(probe[i:i+2000]) for i in range(0, len(probe), 2000)])).max(axis=0), 1e-3)
kf = np.concatenate([np.arange(args.fine, min(100, KMAX), args.fine), np.arange(min(100, KMAX), KMAX, 0.001)])

best = None
for rnd in range(args.refine + 1):
    A = build(krows, scale); log(f'round {rnd}: matrix {A.shape} built')
    b = np.ones(A.shape[0])
    if nt: b[len(krows):] = 0.0
    xs, its = ipm(A, cost/scale, b, args.tol)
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
        a, bb = kf[j-1], kf[j+1]
        for _ in range(40):
            m1, m2 = bb - gr*(bb - a), a + gr*(bb - a)
            if Gval(np.array([m1]), x)[0] < Gval(np.array([m2]), x)[0]: bb = m2
            else: a = m1
        newk.append((a+bb)/2)
    newk = np.array(newk)
    gmin = min(g.min(), Gval(newk, x).min() if len(newk) else 0.0)
    viol = max(0.0, -1 - gmin)
    Ecert = E/(1 + viol)
    tsum = float(x[iT:].sum()) if nt else 0.0
    log(f'round {rnd}: ipm its {its} E {E:.10f} min G {gmin:.12f} viol {viol:.2e} E/(1+viol) {Ecert:.10f} '
        f'D {x[0]:.8f} ramps>0 {(x[1:1+nb]>0).sum()} shells>0 {(x[1+nb:iT]>0).sum()} tails>0 {(x[iT:]>0).sum()} '
        f'sum c {tsum:.4f} (D R = {x[0]*R:.4f}) new rows {len(newk)}')
    if best is None or Ecert < best['Ecert']:
        a_r = x[1:1+nb]; w_s = x[1+nb:iT]; c_t = x[iT:]
        best = dict(R=R, h=H, rows=args.rows, round=rnd, E=E, Ecert=Ecert, viol=viol, D=float(x[0]),
                    ramp_ends=[float(t) for t in bj[a_r > 0]], ramp_coef=[float(t) for t in a_r[a_r > 0]],
                    radii=[float(t) for t in rs[w_s > 0]], weights=[float(t) for t in w_s[w_s > 0]],
                    tail_q=[float(t) for t in tq[c_t > 0]], tail_eps=[float(t) for t in te[c_t > 0]],
                    tail_phase=[int(round(t/(2*np.pi/3))) for t in tp[c_t > 0]], tail_coef=[float(t) for t in c_t[c_t > 0]])
        json.dump(best, open(args.out, 'w'), indent=0)
    if viol < 1e-9 or len(newk) == 0: break
    patch = (newk[:, None] + np.arange(-args.pw, args.pw + 1e-12, args.pd)[None, :]).ravel()
    krows = np.unique(np.round(np.concatenate([krows, newk, patch[patch > 0]]), 7))
log('best', best['Ecert'], 'round', best['round'])
