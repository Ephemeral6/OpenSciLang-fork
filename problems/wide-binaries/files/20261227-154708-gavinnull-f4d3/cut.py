# Independent recomputation of the wide-cutoff "full thermal" numbers.
# Units a = GM = 1. Full thermal f(e)=2e with uniform mean anomaly is the
# microcanonical shell: R=r/a has density ~ R^(3/2) sqrt(2-R), velocity
# direction isotropic and independent of position.  S = s/r has density
# S/sqrt(1-S^2); P(sin^2(theta') > q) = sqrt(1-q).  u^2 = (2-R) S sin^2(theta'),
# g = R S = s/a; at fixed s each orbit has weight g^(-1-gamma), cut g >= x.
# Integration order here: R outer, S inner, and the part REMOVED by the cut
# (region R S < x) is integrated directly, so no near-equal subtraction.
# Peak: dT/dx = 0  <=>  f_d(x) = T_d(x), with f_d the fraction at g = x
# (1-D integral over R at fixed g).  Usage: python cut.py  (multiprocessing)
import sys
from multiprocessing import Pool
import mpmath as mp

DPS = 30


def sq(z):
    return mp.sqrt(z) if z > 0 else mp.mpf(0)


class Model:
    def __init__(self, gam, d, dps=DPS):
        mp.mp.dps = dps
        self.g = mp.mpf(gam)
        self.d = mp.mpf(d)
        self.c = (1 - self.g) / 2
        g = self.g
        self.wR = lambda R: R ** (mp.mpf(1) / 2 - g) * mp.sqrt(2 - R)
        self.ID1 = self.ID(0, 1)
        self.D0 = mp.quad(self.wR, [0, 1, 2]) * self.ID1
        dd = self.d
        self.N0 = mp.quad(lambda R: self.wR(R) * self.IN(R, 1),
                          [0, (2 - dd) / 2, 2 - dd])

    def ID(self, S0, S1):
        # int_{S0}^{S1} S^-gam / sqrt(1-S^2) dS
        return mp.betainc(self.c, mp.mpf(1) / 2, mp.mpf(S0) ** 2, mp.mpf(S1) ** 2) / 2

    def IN(self, R, S1):
        # int_k^{S1} S^-gam (1-S^2)^-1/2 sqrt(1-k/S) dS with k = d/(2-R);
        # written in t = 1-S, delta = 1-k to avoid cancellation near S = 1
        d = self.d
        delta = (2 - R - d) / (2 - R)
        t0 = 1 - mp.mpf(S1)
        if t0 >= delta:
            return mp.mpf(0)
        p = -self.g - mp.mpf(1) / 2
        return mp.quad(lambda t: (1 - t) ** p * sq(delta - t) / mp.sqrt(t * (2 - t)) if t > 0 else mp.mpf(0),
                       [t0, delta])

    def dD(self, x):
        x = mp.mpf(x)
        if x <= 0:
            return mp.mpf(0)
        a = mp.quad(self.wR, [0, x]) * self.ID1
        b = mp.quad(lambda R: self.wR(R) * self.ID(0, x / R), [x, (x + 2) / 2, 2])
        return a + b

    def dN(self, x):
        x = mp.mpf(x)
        d = self.d
        if x <= 0:
            return mp.mpf(0)
        if x >= 2 - d:
            return self.N0
        Rc = 2 * x / (x + d)
        a = mp.quad(lambda R: self.wR(R) * self.IN(R, 1), [0, x])
        b = mp.quad(lambda R: self.wR(R) * self.IN(R, x / R), [x, Rc])
        return a + b

    def T(self, x):
        return (self.N0 - self.dN(x)) / (self.D0 - self.dD(x))

    def uplift(self, x):
        rd, rn = self.dD(x) / self.D0, self.dN(x) / self.N0
        return (rd - rn) / (1 - rd)

    def f(self, x):
        # fraction with u^2 > d among orbits with g = x exactly
        x = mp.mpf(x)
        d = self.d
        k = lambda R: mp.sqrt(R) * mp.sqrt(2 - R) / mp.sqrt((R - x) * (R + x)) if R > x else mp.mpf(0)
        den = mp.quad(k, [x, (x + 2) / 2, 2])
        Rc = 2 * x / (x + d)
        if Rc <= x:
            return mp.mpf(0)
        num = mp.quad(lambda R: k(R) * sq(1 - d * R / ((2 - R) * x)), [x, Rc])
        return num / den


def bisect(fun, lo, hi, tol):
    flo = fun(lo)
    for _ in range(200):
        mid = mp.sqrt(lo * hi) if lo > 0 else (lo + hi) / 2
        fm = fun(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
        if hi - lo < tol * hi:
            break
    return (lo + hi) / 2


def row(args):
    gam, thr = args
    m = Model(gam, thr * thr)
    h = lambda x: m.f(x) - m.T(x)       # >0 left of peak? sign found by scan
    # coarse log scan for the sign change (no use of the claimed values)
    xs = [mp.mpf(10) ** (-7 + 0.25 * i) for i in range(30)]
    xs = [x for x in xs if x < 2 - m.d]
    hv = [h(x) for x in xs]
    flips = [i for i in range(len(xs) - 1) if (hv[i] > 0) != (hv[i + 1] > 0)]
    i = flips[0]
    xp = bisect(h, xs[i], xs[i + 1], mp.mpf(10) ** -12)
    up = m.uplift(xp)
    q = lambda x: m.dN(x) / m.N0 - m.dD(x) / m.D0
    # fall-back: first root of q beyond the peak
    ys = [xp * mp.mpf(1.05) ** j for j in range(1, 200)]
    prev = xp
    for y in ys:
        if y >= 2 - m.d or q(y) > 0:
            break
        prev = y
    xb = bisect(q, prev, min(y, 2 - m.d), mp.mpf(10) ** -12)
    return (gam, thr, m.N0 / m.D0, xp, up, xb, 2 / xp, len(flips), [mp.nstr(xs[j], 4) for j in flips])


if __name__ == "__main__":
    rows = [(-0.5, 1), (-1, 1), (-1.5, 1), (-2, 1), (-0.5, 1.2), (-1, 1.2), (-1.5, 1.2), (-2, 1.2)]
    scan = [(-0.5, t) for t in (1.05, 1.1, 1.15, 1.3, 1.4)] + [(g, 1) for g in (-0.6, -0.75, -0.9, -1.25)]
    which = sys.argv[1] if len(sys.argv) > 1 else "table"
    jobs = rows if which == "table" else scan
    print("gamma thr  T(0)  x_peak  max_uplift  x_fallback  2/x_peak  n_signflips_on_coarse_grid", flush=True)
    with Pool(min(len(jobs), 8)) as p:
        for r in p.imap_unordered(row, jobs):
            print(r[0], r[1], mp.nstr(r[2], 12), mp.nstr(r[3], 12), mp.nstr(r[4], 9),
                  mp.nstr(r[5], 12), mp.nstr(r[6], 7), r[7], r[8], flush=True)
