"""Greedy construction of a hard-core 'pseudo-neighbourhood' realising the R36 dual measure.

Every point p gets a unit direction u_p and a radial interval I_p = [lo_p, hi_p]; the actual radius is random in I_p.
Points are placed slot by slot (increasing radius) so that for every pair the worst-case distance
min_{r in I_p, s in I_q} |r u_p - s u_q| is at least a + margin.

Slots (all intervals rational, see slots() below):
  shell  [c_lo*0.9745, c_hi*0.975]                  14 points
  ramp   [c_lo*(b-h), c_hi*b] for each ramp end b    ceil(mass) points, mass = lam' a_b (b^2-(b-h)^2)/h
  tail   [t, t+h] for t from T0 to RHO0+W            ceil(g(t) * rho_t * 4pi/3 ((t+h)^3 - t^3)) points
usage: python construct.py cert-R36.json --a 738863/1000000 --rho0 36.1 --W 4 --rmax 44 --out pts.npz
"""
import argparse, json, math, sys, time
from fractions import Fraction as Fr
import numpy as np
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser()
ap.add_argument('cert'); ap.add_argument('--a', default='738863/1000000')
ap.add_argument('--rho0', default='361/10'); ap.add_argument('--W', default='4')
ap.add_argument('--rmax', type=float, default=1e9)
ap.add_argument('--margin', type=float, default=2e-5)
ap.add_argument('--cand', type=float, default=10.0)
ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--out', default='pts.npz')
args = ap.parse_args()

C = json.load(open(args.cert))
A = Fr(args.a); a = float(A)
ETA = Fr(29999, 10**12)
LAM = Fr(C['lam'])/(1 - ETA)                         # lambda' of e3ce / r36
C_LO, C_HI = Fr('0.999956829463'), Fr('0.999956829464')   # enclosure of c (e3ce, hardcore.py basic)
H = Fr(C['h']); R = Fr(C['R']); D = Fr(C['D'])
PI_LO = Fr(314159265, 10**8)
RHO_T = LAM*D/(4*PI_LO*C_LO**3)                      # upper bound for the tail density lam' D/(4 pi c^3)
RHO0 = Fr(args.rho0); W = Fr(args.W)
G = W/(W - A)                                        # over-coverage needed in the junction zone
T0 = Fr(3599, 100)                                   # < c_lo * 36
HT = Fr(1, 50)

def slots():
    out = []
    w = [Fr(x) for x in C['weights']]; rr = [Fr(x) for x in C['radii']]
    assert len(rr) == 2 and rr[0] == Fr(1949, 2000) and rr[1] == Fr(39, 40)
    out.append(('shell', C_LO*rr[0], C_HI*rr[1], 14, LAM*(w[0] + w[1])))
    for b, ac in zip(C['ramp_ends'], C['ramp_coef']):
        b = Fr(b); ac = Fr(ac)
        if ac == 0: continue
        m = LAM*ac*(b*b - (b - H)**2)/H
        out.append(('ramp', C_LO*(b - H), C_HI*b, math.ceil(m), m))
    t = T0
    while t < RHO0 + W:
        m = RHO_T*4*Fr(355, 113)/3*((t + HT)**3 - t**3)   # 355/113 > pi: upper bound of the mass
        g = G if t + HT > RHO0 else 1
        out.append(('tail', t, t + HT, math.ceil(g*m), g*m))
        t += HT
    out.sort(key=lambda s: (s[1], s[2]))
    return out

def mind2(r1, r2, s1, s2, cth):
    """min over r in [r1,r2], s in [s1,s2] of r^2 + s^2 - 2 r s cth (vectorised, cth <= 1)."""
    best = None
    for (rf, sf) in ((r1, None), (r2, None), (None, s1), (None, s2)):
        if rf is not None:
            s = np.clip(cth*rf, s1, s2); r = rf
        else:
            r = np.clip(cth*sf, r1, r2); s = sf
        q = r*r + s*s - 2*r*s*cth
        best = q if best is None else np.minimum(best, q)
    return best

def fib(n, rng):
    i = np.arange(n) + 0.5
    z = 1 - 2*i/n; phi = i*math.pi*(3 - math.sqrt(5))
    s = np.sqrt(1 - z*z)
    v = np.stack([s*np.cos(phi), s*np.sin(phi), z], 1)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return v @ q.T

def main():
    rng = np.random.default_rng(args.seed)
    S = slots()
    print(f'slots {len(S)}  lam\' = {float(LAM):.12f}  rho_t <= {float(RHO_T):.9f}  g = {float(G):.6f}  a = {a}', flush=True)
    thr2 = (a + args.margin)**2
    U = np.zeros((0, 3)); LO = np.zeros(0); HI = np.zeros(0); SID = np.zeros(0, dtype=np.int64)
    t0 = time.time(); fails = 0; total = 0
    for k, (kind, lo, hi, n, m) in enumerate(S):
        lo_f, hi_f = float(lo), float(hi)
        if lo_f > args.rmax: break
        if n == 0: continue
        act = np.nonzero(HI > lo_f - a - 0.2)[0]
        tree = cKDTree(U[act]*((LO[act] + HI[act])/2)[:, None]) if len(act) else None
        rmid = (lo_f + hi_f)/2
        ok = False; best = 0
        for attempt in range(6):
            M = int(max(args.cand*n*(2**attempt), 64))
            V = fib(M, rng)
            good = np.ones(M, bool); clear = np.full(M, 9.0)
            if tree is not None:
                nb = tree.query_ball_point(V*rmid, a + 0.1)
                for j, lst in enumerate(nb):
                    if not lst: continue
                    idx = act[np.array(lst)]
                    cth = U[idx] @ V[j]
                    q = mind2(lo_f, hi_f, LO[idx], HI[idx], cth)
                    mq = q.min(); clear[j] = mq
                    if mq < thr2: good[j] = False
            cand = np.nonzero(good)[0]
            if len(cand) < n: continue
            order = cand[np.argsort(clear[cand], kind='stable')]   # tightest first
            P = V[order]
            ct = cKDTree(P*rmid)
            pairs = ct.query_pairs(a + 0.1, output_type='ndarray')
            adj = [[] for _ in range(len(order))]
            if len(pairs):
                cth = np.einsum('ij,ij->i', P[pairs[:, 0]], P[pairs[:, 1]])
                q = mind2(lo_f, hi_f, lo_f, hi_f, cth)
                for (i, j), qq in zip(pairs, q):
                    if qq < thr2: adj[i].append(j); adj[j].append(i)
            taken = np.zeros(len(order), bool); blocked = np.zeros(len(order), bool); chosen = []
            for i in range(len(order)):
                if blocked[i]: continue
                chosen.append(i); taken[i] = True
                for j in adj[i]: blocked[j] = True
                if len(chosen) == n: break
            best = max(best, len(chosen))
            if len(chosen) == n:
                ok = True; break
        if not ok:
            fails += 1
            print(f'FAIL slot {k} {kind} [{lo_f:.4f},{hi_f:.4f}] need {n}, best {best}', flush=True)
            if fails > 20: break
            continue
        newU = P[chosen]
        U = np.vstack([U, newU]); LO = np.concatenate([LO, np.full(n, lo_f)]); HI = np.concatenate([HI, np.full(n, hi_f)])
        SID = np.concatenate([SID, np.full(n, k)]); total += n
        if k % 100 == 0:
            print(f'slot {k} {kind} r={lo_f:.3f} n={n} total {total} attempts {attempt+1} ({time.time()-t0:.0f}s)', flush=True)
    np.savez_compressed(args.out, U=U, SID=SID)
    print(f'done: {total} points, {fails} failed slots, {time.time()-t0:.0f}s')

if __name__ == '__main__':
    main()
