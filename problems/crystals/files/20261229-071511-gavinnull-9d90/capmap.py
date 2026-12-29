"""Capped two-point dual LP (floating point, not a proof; prove.py checks the rounded output).

Pseudo-neighbour measure  nu = sum_i w_i sigma_{r_i} + sum_j a_j rho_j + (D/4pi) 1_{|x|>=R} dx,
rho_j = radial density 2r/h on [b_j - h, b_j]  (the measure family of 13c8),
mu = delta_0 + nu - (D/4pi) dx  must be positive definite:
  F(k) = 1 + sum w sinc(k r) + sum a 4 sin(k p) sin(k h/2)/(h k^2) - D (sin kR - kR cos kR)/k^3 >= eta.
Envelope constraint  int phi dnu <= K0,  phi = sum of weights on intervals (lo, hi] (piecewise constant).
Minimise E = (1/2) int V dnu.  By the 627b argument, E is a ceiling for every bound
-H(0)/2 - (1/2) sum lam_j K_j with H <= V + sum lam_j g_j, g_j <= phi, K_j >= K0.

usage: python capmap.py --env "lo:hi:wt,..." --K K0 [--R 12] [--h 0.01] [--out file.json]
"""
import argparse, json, time, sys
import numpy as np
from scipy.linalg import cho_factor, cho_solve

def V(r): return r**-12 - 2*r**-6
def Phi(r): return -r**-10/5 + r**-4          # Phi' = 2 r V

def build(R, h, rmin, shells, R1=None, h2=None):
    """ramps of width h on [rmin, R1] and width h2 on [R1, R] (R1 = R: one width); returns ends, widths."""
    if R1 is None or R1 >= R: R1, h2 = R, h
    n1 = int(round((R1 - rmin)/h)); n2 = int(round((R - R1)/h2))
    b1 = np.round(R1 - h*np.arange(n1)[::-1], 9); b2 = np.round(R - h2*np.arange(n2)[::-1], 9)
    bj = np.concatenate([b1, b2]); hj = np.concatenate([np.full(n1, h), np.full(n2, h2)])
    s0, s1, ds = shells
    rs = np.round(np.arange(s0, s1 + 1e-12, ds), 9)
    tail = R**-9/9 - 2*R**-3/3
    cost = np.concatenate([[tail/2], (Phi(bj) - Phi(bj - hj))/hj/2, V(rs)/2])
    return bj, hj, rs, cost

def basis(k, R, h, bj, rs):
    k = np.asarray(k, float)[:, None]
    x0 = k*R; small = x0 < 0.05; ks = np.where(small, 1.0, k); x = ks*R; xx = x0**2
    ball = np.where(small, R**3*(1/3 - xx/30 + xx**2/840 - xx**3/45360), (np.sin(x) - x*np.cos(x))/ks**3)
    a = bj - h
    kz = np.where(k == 0, 1.0, k)
    ramp = np.where(k == 0, (bj**2 - a**2)/h, 4*np.sin(kz*(a + bj)/2)*np.sin(kz*h/2)/(h*kz**2))
    shell = np.sinc(k*rs/np.pi)
    return np.hstack([-ball, ramp, shell])

def env_row(env, R, h, bj, rs):
    """int phi dnu per unit coefficient (exact for ramps cut at grid points; ramps are split by the cut)."""
    row = np.zeros(1 + len(bj) + len(rs))
    for lo, hi, wt in env:
        # ramps: radial density 2r/h on [b-h, b]; mass in (lo, hi] = (clip^2 - clip^2)/h
        a = bj - h
        u = np.clip(hi, a, bj); l = np.clip(lo, a, bj)
        row[1:1+len(bj)] += wt*(u**2 - l**2)/h
        row[1+len(bj):] += wt*((rs > lo + 1e-12) & (rs <= hi + 1e-12))
        if hi > R: raise SystemExit('envelope beyond R not supported')
    return row

def ipm(A, c, b, tol=1e-10, maxit=120):
    """min c'x s.t. A x <= b, x >= 0, dense primal-dual interior point (Mehrotra), normal equations A'WA.
    Adapted from lp_ipm.py of record 20261227-031208-gavinnull-13c8.  Returns x and the row duals z >= 0."""
    m, n = A.shape
    x = np.ones(n); s = np.maximum(b - A @ x, 1.0); z = np.ones(m); v = np.ones(n)
    best = (np.inf, x.copy(), z.copy())
    for it in range(maxit):
        rd = c + A.T @ z - v; rp = A @ x + s - b
        mu = (s @ z + x @ v)/(m + n)
        pobj = c @ x; dobj = -b @ z
        q = max(abs(pobj - dobj)/(1 + abs(pobj)), np.linalg.norm(rp, np.inf)/(1 + np.linalg.norm(b, np.inf)),
                np.linalg.norm(rd, np.inf)/(1 + np.linalg.norm(c, np.inf)))
        if q < best[0]: best = (q, x.copy(), z.copy())
        if q < tol: break
        W = z/s
        AW = A*np.sqrt(W)[:, None]
        N = AW.T @ AW; del AW
        N[np.diag_indices(n)] += v/x
        try: Fc = cho_factor(N)
        except np.linalg.LinAlgError:
            N[np.diag_indices(n)] += 1e-12*np.trace(N)/n; Fc = cho_factor(N)
        def step(rs_, rx_):
            dx = cho_solve(Fc, -rd - A.T @ (W*rp + rs_/s) + rx_/x)
            dz = W*(A @ dx + rp) + rs_/s
            return dx, (rs_ - s*dz)/z, dz, (rx_ - v*dx)/x
        def ms(u, du):
            neg = du < 0
            return min(1.0, np.min(-u[neg]/du[neg])) if neg.any() else 1.0
        dx, ds, dz, dv = step(-s*z, -x*v)
        ap_ = min(ms(s, ds), ms(x, dx)); ad_ = min(ms(z, dz), ms(v, dv))
        mu_aff = ((s + ap_*ds) @ (z + ad_*dz) + (x + ap_*dx) @ (v + ad_*dv))/(m + n)
        sig = (mu_aff/mu)**3
        dx, ds, dz, dv = step(-s*z + sig*mu - ds*dz, -x*v + sig*mu - dx*dv)
        ap_ = 0.995*min(ms(s, ds), ms(x, dx)); ad_ = 0.995*min(ms(z, dz), ms(v, dv))
        x += ap_*dx; s += ap_*ds; z += ad_*dz; v += ad_*dv
    return best[1], best[2], best[0]

def lpsolve(cost, A, b, free):
    """columns outside `free` are fixed at 0; columns scaled to unit max; returns x, z, quality."""
    idx = np.flatnonzero(free)
    As = A[:, idx]; sc = np.maximum(np.abs(As).max(axis=0), 1e-3)
    xs, z, q = ipm(As/sc, cost[idx]/sc, b)
    x = np.zeros(len(cost)); x[idx] = xs/sc
    x[x < 1e-13*x.max()] = 0.0
    return x, z, q

def solve(env, K0, R=12.0, h=0.01, rmin=0.85, shells=(0.85, 1.75, 0.0025), eta=1e-4,
          kmax=400.0, rounds=40, log=print, kstep=0.01, ks0=None, R1=None, h2=None):
    bj, h, rs, cost = build(R, h, rmin, shells, R1, h2)
    n = len(cost)
    ks = ks0 if ks0 is not None else np.concatenate([np.arange(0, 60, 0.4*kstep), np.arange(60, 150, kstep), np.arange(150, kmax, 5*kstep)])
    kfine = np.concatenate([np.arange(0, 150, 0.001), np.arange(150, kmax, 0.005)])
    er = env_row(env, R, h, bj, rs) if env else None
    # forbid columns that would be counted with phi > 0 when K0 = 0 (keeps the LP small)
    free = np.ones(n, bool)
    if er is not None and K0 == 0:
        free = er <= 0
    t0 = time.time(); x = None; val = None; mu = 0.0
    for it in range(rounds):
        A = -basis(ks, R, h, bj, rs)
        b = np.full(len(ks), 1 - eta)
        if er is not None:
            A = np.vstack([A, er]); b = np.append(b, K0)
        x, z, q = lpsolve(cost, A, b, free)
        del A
        val = float(cost @ x)
        if er is not None: mu = -float(z[-1])
        nz = np.flatnonzero(x > 0)
        G = np.concatenate([basis(kfine[j:j+4000], R, h, bj, rs)[:, nz] @ x[nz] for j in range(0, len(kfine), 4000)])
        Fm = 1 + G
        log(f'  K0 {K0:.5f} round {it} E {val:.8f} minF {Fm.min():.2e} at {kfine[np.argmin(Fm)]:.3f} dE/dK {mu:.5f} '
            f'ipm {q:.0e} rows {len(ks)} nz {len(nz)} t {time.time()-t0:.0f}s')
        if Fm.min() > -1e-6: break
        idx = np.flatnonzero((Fm[1:-1] <= Fm[:-2]) & (Fm[1:-1] <= Fm[2:]) & (Fm[1:-1] < eta)) + 1
        ks = np.unique(np.concatenate([ks, kfine[idx], kfine[idx] + 0.0005, kfine[idx] - 0.0005]))
    viol = max(0.0, -float(Fm.min()))
    return dict(Ecert=val/(1 + viol), viol=viol, E=val, mu=mu, ks=ks, x=x, bj=bj, hj=h, rs=rs, R=R, h=h, minF=float(Fm.min()),
                env=env, K0=K0, envmass=float(er @ x) if er is not None else None)

def parse_env(s):
    if not s: return []
    return [tuple(map(float, p.split(':'))) for p in s.split(',')]

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--env', default=''); ap.add_argument('--K', type=float, default=0)
    ap.add_argument('--R', type=float, default=12.0); ap.add_argument('--h', type=float, default=0.01)
    ap.add_argument('--rmin', type=float, default=0.85); ap.add_argument('--R1', type=float); ap.add_argument('--h2', type=float)
    ap.add_argument('--shells', default='0.85:1.75:0.0025')
    ap.add_argument('--eta', type=float, default=1e-4)
    ap.add_argument('--out'); ap.add_argument('--rounds', type=int, default=8); ap.add_argument('--kstep', type=float, default=0.01)
    a = ap.parse_args()
    env = parse_env(a.env)
    r = solve(env, a.K, R=a.R, h=a.h, rmin=a.rmin, shells=tuple(map(float, a.shells.split(':'))), eta=a.eta, rounds=a.rounds, kstep=a.kstep, R1=a.R1, h2=a.h2)
    if r is None: sys.exit(1)
    x = r['x']; nb = len(r['bj'])
    print(f"RESULT env={a.env} K0={a.K} R={a.R} E={r['E']:.8f} Ecert={r['Ecert']:.8f} minF={r['minF']:.2e} envmass={r['envmass']}")
    w = x[1+nb:]
    for i in np.flatnonzero(w > 1e-3): print(f"   shell r={r['rs'][i]:.4f} w={w[i]:.4f}")
    if a.out:
        json.dump(dict(R=a.R, D=float(x[0]), ramp_h=[float(t) for t, c in zip(r['hj'], x[1:1+nb]) if c > 0], env=env, K0=a.K, E=r['E'], Ecert=r['Ecert'], viol=r['viol'], eta=a.eta,
                       ramp_ends=[float(t) for t, c in zip(r['bj'], x[1:1+nb]) if c > 0],
                       ramp_coef=[float(c) for c in x[1:1+nb] if c > 0],
                       radii=[float(t) for t, c in zip(r['rs'], w) if c > 0],
                       weights=[float(c) for c in w if c > 0]), open(a.out, 'w'))
