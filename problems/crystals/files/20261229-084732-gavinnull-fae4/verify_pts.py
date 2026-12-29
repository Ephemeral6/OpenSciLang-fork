"""Exact check of the hard-core realisation of the R36 dual measure (record crystals, c-newlemma).

Checks, in exact rational / integer arithmetic:
  (1) slot table: every ramp of the certificate with a_b > 0 has a slot whose point count n >= its mass
      lam' a_b (b^2-(b-h)^2)/h; the shell slot has 14 >= lam'(w0+w1) points; tail slots tile [T0, rho0+W]
      with T0 <= c_lo*36 and n >= g * (upper bound of the tail mass), g = W/(W-a);
  (2) every direction is an exact rational unit vector (stereographic integers at scale 2^24, from pack.py);
      every radial interval lies in r >= a;
  (3) every pair whose nominal distance is < a + 0.1 has worst-case distance
      min_{r in I_p, s in I_q} |r u_p - s u_q| >= a (exact, Fractions); pairs farther apart cannot violate
      (each interval has half-width <= 0.0101, so worst case >= nominal - 0.0202);
  (4) junction: FCC with nearest distance a has density sqrt2/a^3 >= g * rho_t (rational bounds).
usage: python verify_pts.py cert-R36.json pts.npz --a 738863/1000000 --rho0 361/10 --W 4 [--procs 16]
"""
import argparse, json, math, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool
import numpy as np
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser()
ap.add_argument('cert'); ap.add_argument('pts')
ap.add_argument('--a', default='738863/1000000'); ap.add_argument('--rho0', default='361/10'); ap.add_argument('--W', default='4')
ap.add_argument('--procs', type=int, default=1)
ap.add_argument('--corrupt', action='store_true', help='negative control: give point 0 the direction of point 1')
args = ap.parse_args()

C = json.load(open(args.cert))
A = Fr(args.a); A2 = A*A
ETA = Fr(29999, 10**12); LAM = Fr(C['lam'])/(1 - ETA)
C_LO, C_HI = Fr('0.999956829463'), Fr('0.999956829464')
H = Fr(C['h']); D = Fr(C['D']); RHO0 = Fr(args.rho0); W = Fr(args.W); G = W/(W - A)
PI_LO, PI_HI = Fr(314159265, 10**8), Fr(355, 113)
RHO_T = LAM*D/(4*PI_LO*C_LO**3)
T0 = Fr(3599, 100); HT = Fr(1, 50)

def slot_table():
    """independent re-derivation of the slot list: (lo, hi, n_required)."""
    S = []
    w = [Fr(x) for x in C['weights']]; rr = [Fr(x) for x in C['radii']]
    assert rr == [Fr(1949, 2000), Fr(39, 40)]
    assert 14 >= LAM*(w[0] + w[1])
    S.append((C_LO*rr[0], C_HI*rr[1], 14))
    for b, ac in zip(C['ramp_ends'], C['ramp_coef']):
        b = Fr(b); ac = Fr(ac)
        assert ac >= 0
        if ac:
            m = LAM*ac*(b*b - (b - H)**2)/H
            n = -((-m.numerator)//m.denominator)
            assert n >= m
            S.append((C_LO*(b - H), C_HI*b, n))
    assert T0 <= C_LO*Fr(C['R'])
    t = T0
    while t < RHO0 + W:
        m = RHO_T*4*PI_HI/3*((t + HT)**3 - t**3)*(G if t + HT > RHO0 else 1)
        S.append((t, t + HT, -((-m.numerator)//m.denominator)))
        t += HT
    assert t >= RHO0 + W
    S.sort(key=lambda s: (s[0], s[1]))
    return S

SC = 1 << 24
def rat_dir(x, y, sgn):
    """exact rational unit vector from stereographic integers: (X, Y, Z, d) with X^2+Y^2+Z^2 = d^2."""
    d = SC*SC + x*x + y*y
    v = (2*x*SC, 2*y*SC, sgn*(SC*SC - x*x - y*y), d)
    assert v[0]**2 + v[1]**2 + v[2]**2 == d*d
    return v

def qmin(r1, r2, s1, s2, cth):
    best = None
    for rf, sf in ((r1, None), (r2, None), (None, s1), (None, s2)):
        if rf is not None:
            r = rf; s = min(max(cth*rf, s1), s2)
        else:
            s = sf; r = min(max(cth*sf, r1), r2)
        q = r*r + s*s - 2*r*s*cth
        if best is None or q < best: best = q
    return best

def work(chunk):
    pairs, RD, LOq, HIq = chunk
    worst = None; bad = []
    for i, j in pairs:
        X1, Y1, Z1, d1 = RD[i]; X2, Y2, Z2, d2 = RD[j]
        cth = Fr(X1*X2 + Y1*Y2 + Z1*Z2, d1*d2)
        q = qmin(LOq[i], HIq[i], LOq[j], HIq[j], cth)
        if q < A2: bad.append((i, j, float(q)))
        if worst is None or q < worst[0]: worst = (q, i, j)
    return worst, bad

def main():
    t0 = time.time()
    S = slot_table()
    z = np.load(args.pts); cnt = z['count']
    assert len(cnt) == len(S) and cnt.min() >= 0
    SID = np.repeat(np.arange(len(S)), cnt)
    print(f'slots {len(S)}; points {len(SID)}; lam\' = {float(LAM):.12f}; rho_t <= {float(RHO_T):.9f}; g = W/(W-a) = {float(G):.6f}')
    # (1) counts per slot
    short = [k for k in range(len(S)) if cnt[k] < S[k][2]]
    assert not short, f'slots with too few points: {short[:10]}'
    print(f'(1) every slot has n >= required count (total required {sum(s[2] for s in S)})')
    LOq = [S[k][0] for k in SID]; HIq = [S[k][1] for k in SID]
    assert all(lo >= A for lo in LOq)
    assert max(float(S[k][1] - S[k][0]) for k in range(len(S))) <= 0.0202
    # (2) rational directions
    assert set(np.unique(z['pole']).tolist()) <= {-1, 1}
    RD = [rat_dir(int(x), int(y), int(s)) for x, y, s in zip(z['X'], z['Y'], z['pole'])]
    if args.corrupt: RD[0] = RD[1]
    Uq = np.array([[v[0]/v[3], v[1]/v[3], v[2]/v[3]] for v in RD])
    print(f'(2) {len(RD)} exact rational unit vectors; all radial intervals lie in r >= a')
    # (3) pairs
    mid = np.array([float((S[k][0] + S[k][1])/2) for k in SID])
    tree = cKDTree(Uq*mid[:, None])
    pairs = tree.query_pairs(float(A) + 0.1, output_type='ndarray')
    print(f'(3) candidate pairs (nominal distance < a + 0.1): {len(pairs)}', flush=True)
    nch = max(1, args.procs*8)
    # each chunk carries only the data it needs
    chunks = []
    for c in np.array_split(pairs, nch):
        idx = np.unique(c)
        loc = {int(g): l for l, g in enumerate(idx)}
        cc = [(loc[int(i)], loc[int(j)]) for i, j in c]
        chunks.append((cc, [RD[g] for g in idx], [LOq[g] for g in idx], [HIq[g] for g in idx]))
    if args.procs > 1:
        with Pool(args.procs) as p: res = p.map(work, chunks, chunksize=1)
    else: res = list(map(work, chunks))
    bad = sum((r[1] for r in res), [])
    worst = min(r[0][0] for r in res if r[0] is not None)
    if bad:
        print(f'NOT VALID: {len(bad)} pairs closer than a, e.g. {bad[:3]}'); sys.exit(1)
    print(f'    all pairs have worst-case distance >= a; smallest worst-case distance^2 = {float(worst):.9f} (a^2 = {float(A2):.9f})')
    # (4) junction
    S2_LO = Fr(14142135, 10**7)
    rho_fcc = S2_LO/A**3
    assert rho_fcc >= G*RHO_T
    lo6 = math.floor(rho_fcc*10**6)/10**6; hi6 = math.ceil(G*RHO_T*10**6)/10**6   # directed rounding for display
    print(f'(4) FCC density sqrt2/a^3 >= {lo6:.6f} >= {hi6:.6f} >= g*rho_t')
    # (5) exact energy of the realised measure for the choice c = c_lo (any c in [c_lo, c_hi] is covered)
    rad = [Fr(x) for x in C['radii']]; wt = [Fr(x) for x in C['weights']]
    be = [Fr(x) for x in C['ramp_ends']]; ac = [Fr(x) for x in C['ramp_coef']]; R = Fr(C['R'])
    def An(n):
        s = sum(w*r**(-n) for r, w in zip(rad, wt))
        s += sum(q*Fr(2)/H*(b**(2 - n) - (b - H)**(2 - n))/(2 - n) for b, q in zip(be, ac))
        return s + D*R**(3 - n)/(n - 3)
    A6, A12 = An(6), An(12); c = C_LO
    def up(x, d=12):
        qq = 10**d; n = math.ceil(x*qq)
        return ('-' if n < 0 else '') + f'{abs(n)//qq}.{abs(n) % qq:0{d}d}'
    for name, lam in (("lam' = lam/(1-eta) (F >= eta from lj-r36-fft-check)", LAM), ('lam (F > 0 from 13c8 verify.py)', Fr(C['lam']))):
        E = lam*(A12/c**12 - 2*A6/c**6)/2
        print(f'(5) {name}: (1/2) int V dm at c = c_lo is exactly <= {up(E)}')
    print(f'VALID ({time.time()-t0:.0f}s)')

if __name__ == '__main__':
    main()
