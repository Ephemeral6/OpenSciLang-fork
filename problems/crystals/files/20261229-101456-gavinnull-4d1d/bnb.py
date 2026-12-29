"""Branch-and-bound search (float64, not yet rigorous) for
   F(x) = Z3(G)^2 / Z6(G),  G = [[1,f,e],[f,b,d],[e,d,c]],  x = (b,c,d,e,f),
over region C:  1<=b<=4, b<=c<=25/4, |d|<=b/2, 0<=e,f<=1/2, and
   1+b+2(s1 e + s2 d + s1 s2 f) >= 0  for s1,s2 = +-1.
Boxes are discarded if (i) they miss the region, (ii) the upper bound of F < FTHR,
or (iii) they lie inside a local box around an FCC representative.
Leaves are written to leaves.npy for rigorous re-certification (cert.py)."""
import numpy as np, sys, time
from scipy.special import erfc

PI = np.pi
KD = 6   # direct / reciprocal cube for Ewald (Z3)
K6 = 5   # cube for the truncated Z6 lower bound

def cube(K):
    r = np.arange(-K, K + 1)
    N = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
    return N[np.any(N != 0, axis=1)]

def coef(N):
    n1, n2, n3 = N.T.astype(float)
    C = np.stack([n2 * n2, n3 * n3, 2 * n2 * n3, 2 * n1 * n3, 2 * n1 * n2], 1)
    return n1 * n1, C

ND = cube(KD); c0D, CD = coef(ND)
N6 = cube(K6); c06, C6 = coef(N6)
# reciprocal: k^T adj k = A11 k1^2 + A22 k2^2 + A33 k3^2 + 2A12 k1k2 + 2A13 k1k3 + 2A23 k2k3
k1, k2, k3 = ND.T.astype(float)
CR = np.stack([k1 * k1, k2 * k2, k3 * k3, 2 * k1 * k2, 2 * k1 * k3, 2 * k2 * k3], 1)

def lin_range(c0, C, lo, hi):
    Cp, Cn = np.maximum(C, 0), np.minimum(C, 0)
    qmin = c0 + lo @ Cp.T + hi @ Cn.T
    qmax = c0 + hi @ Cp.T + lo @ Cn.T
    return qmin, qmax

def imul(al, ah, bl, bh):
    p = np.stack([al * bl, al * bh, ah * bl, ah * bh])
    return p.min(0), p.max(0)

def isq(l, h):
    lo = np.where((l <= 0) & (h >= 0), 0.0, np.minimum(l * l, h * h))
    return lo, np.maximum(l * l, h * h)

def G3(x):
    return np.exp(-x) * (x * x + 2 * x + 2) / x**3

def Gm(x):
    return (2 / 3) * np.exp(-x) * (1 - 2 * x) + (4 / 3) * x**1.5 * np.sqrt(PI) * erfc(np.sqrt(x))

def upperF(lo, hi):
    b = (lo[:, 0], hi[:, 0]); c = (lo[:, 1], hi[:, 1]); d = (lo[:, 2], hi[:, 2])
    e = (lo[:, 3], hi[:, 3]); f = (lo[:, 4], hi[:, 4])
    bc = imul(*b, *c); d2 = isq(*d); e2 = isq(*e); f2 = isq(*f)
    cf2 = imul(*c, *f2); be2 = imul(*b, *e2)
    de = imul(*d, *e); def_ = imul(*de, *f)
    det_lo = bc[0] - d2[1] - cf2[1] + 2 * def_[0] - be2[1]
    det_hi = bc[1] - d2[0] - cf2[0] + 2 * def_[1] - be2[0]
    fc = imul(*f, *c); fd = imul(*f, *d); be = imul(*b, *e); ef = imul(*e, *f)
    A = [(bc[0] - d2[1], bc[1] - d2[0]), (c[0] - e2[1], c[1] - e2[0]), (b[0] - f2[1], b[1] - f2[0]),
         (de[0] - fc[1], de[1] - fc[0]), (fd[0] - be[1], fd[1] - be[0]), (ef[0] - d[1], ef[1] - d[0])]
    Alo = np.stack([a[0] for a in A], 1); Ahi = np.stack([a[1] for a in A], 1)
    CRp, CRn = np.maximum(CR, 0), np.minimum(CR, 0)
    num_lo = Alo @ CRp.T + Ahi @ CRn.T
    qmin, _ = lin_range(c0D, CD, lo, hi)
    _, qmax6 = lin_range(c06, C6, lo, hi)
    ok = (det_lo > 0) & (qmin.min(1) > 0)
    det_lo_s = np.where(ok, det_lo, 1.0)
    detc = np.clip(0.5 * (det_lo + det_hi), 1e-9, None)
    alpha = detc ** (-1 / 3)
    tr_hi = 1 + b[1] + c[1]
    lam_lo = 4 * det_lo_s / tr_hi**2
    with np.errstate(all="ignore"):
        S1 = G3(PI * alpha[:, None] * np.where(qmin > 0, qmin, np.nan)).sum(1)
        qs = np.where(num_lo > 0, num_lo / det_hi[:, None], 0.0) / alpha[:, None]
        S2 = Gm(PI * qs).sum(1)
        ks = np.arange(KD + 1, KD + 40, dtype=float)
        cnt = 24 * ks**2 + 2
        T1 = (cnt * G3(PI * (alpha * lam_lo)[:, None] * ks**2)).sum(1)
        T2 = (cnt * Gm(PI * ks**2 / (alpha * tr_hi)[:, None])).sum(1)
        V = alpha**1.5 * np.sqrt(det_lo_s)
        Z3 = alpha**3 * (PI**3 / 2) * (S1 + T1 + (S2 + T2 + 2 / 3) / V - 1 / 3)
        Z6 = (qmax6 ** -6.0).sum(1)
        Fu = Z3 * Z3 / Z6
    return np.where(ok, Fu, np.inf)

def outside(lo, hi):
    """True if the box certainly misses region C."""
    b0, c0, d0, e0, f0 = lo.T; b1, c1, d1, e1, f1 = hi.T
    out = (c1 < b0) | (d0 > b1 / 2) | (d1 < -b1 / 2)
    for s1 in (1, -1):
        for s2 in (1, -1):
            # max over box of 1+b+2(s1 e + s2 d + s1 s2 f)
            m = 1 + b1 + 2 * (np.where(s1 > 0, e1, -e0) + np.where(s2 > 0, d1, -d0)
                              + np.where(s1 * s2 > 0, f1, -f0))
            out |= m < 0
    return out

def inside_local(lo, hi, reps, w):
    res = np.zeros(len(lo), bool)
    for r in reps:
        res |= np.all((lo >= r - w) & (hi <= r + w), 1)
    return res

def run(FTHR, reps, w, maxit=60, chunk=4000):
    lo = np.array([[1, 1, -2, 0, 0]], float); hi = np.array([[4, 6.25, 2, .5, .5]], float)
    leaves = []; loc = []
    t0 = time.time()
    for it in range(maxit):
        if len(lo) == 0:
            break
        o = outside(lo, hi)
        lo, hi = lo[~o], hi[~o]
        L = inside_local(lo, hi, reps, w)
        loc.append(np.stack([lo[L], hi[L]], 1)); lo, hi = lo[~L], hi[~L]
        Fu = np.concatenate([upperF(lo[i:i + chunk], hi[i:i + chunk]) for i in range(0, len(lo), chunk)]) if len(lo) else np.zeros(0)
        good = Fu < FTHR
        leaves.append(np.concatenate([lo[good], hi[good], Fu[good, None]], 1))
        lo, hi = lo[~good], hi[~good]
        # bisect along the widest (scaled) coordinate
        wdt = (hi - lo) * np.array([1, 1, 1, 2, 2])
        j = wdt.argmax(1)
        mid = 0.5 * (lo[np.arange(len(lo)), j] + hi[np.arange(len(lo)), j])
        lo2, hi2 = lo.copy(), hi.copy()
        hi[np.arange(len(lo)), j] = mid; lo2[np.arange(len(lo)), j] = mid
        lo = np.concatenate([lo, lo2]); hi = np.concatenate([hi, hi2])
        print(it, "active", len(lo), "leaves", sum(len(x) for x in leaves), "local", sum(len(x) for x in loc),
              "t=%.0f" % (time.time() - t0), flush=True)
        if len(lo) > 3_000_000:
            print("too many boxes"); break
    return np.concatenate(leaves), np.concatenate(loc), lo, hi

if __name__ == "__main__":
    w = float(sys.argv[1]) if len(sys.argv) > 1 else 0.02
    reps = np.array([(1, 1, .5, .5, .5), (1, 1, 0, .5, .5), (1, 1, -.5, 0, .5), (1, 1, -.5, .5, 0),
                     (1, 1, .5, 0, .5), (1, 1, .5, .5, 0)], float)
    FTHR = 17.2204003
    leaves, loc, alo, ahi = run(FTHR, reps, w)
    np.save("leaves.npy", leaves); np.save("local.npy", loc)
    print("remaining active", len(alo))
    if len(alo):
        np.save("active_lo.npy", alo); np.save("active_hi.npy", ahi)
        print(np.round(alo[:20], 4)); print(np.round(ahi[:20], 4))
