# Independent quadrature for the full thermal (f(e)=2e) wide-binary model with an
# upper cutoff a_max.  Units a = GM = 1 per orbit; u^2 = v_perp^2 * s / (GM).
# Derivation used here (independent of the record under review):
#   ergodic (thermal) orbits at fixed a: p(r) = (2/pi) r^2 sqrt(2/r - 1), 0<r<2,
#   velocity direction isotropic given position, |v|^2 = 2/r - 1 (vis-viva);
#   line of sight isotropic: S = s/r = sqrt(1-mu1^2), v_perp^2 = |v|^2 (1-mu2^2),
#   mu1, mu2 independent uniform on [-1,1].
#   Power-law a density a^gamma at fixed observed s gives weight g^(-1-gamma),
#   g = s/a, and a <= a_max means g >= x = s/a_max.
# Integrating mu2 analytically and changing (r,S)->(g,S) gives
#   N_d(x) = int_x^{2-d} g^(1/2-gamma) K(g+d) dg,
#   K(t)   = int_{t/2}^1 sqrt(2S-t) / (S^2 sqrt(1-S^2)) dS,
#   T_d(x) = Pr(u^2 > d | s) = N_d(x) / N_0(x).
# K is evaluated with S = t/2 + (1-t/2) sin^2(th), which removes both endpoint
# singularities: K(t) = 2 sqrt2 (1-t/2) int_0^{pi/2} sin^2 th / (S^2 sqrt(1+S)) dth.
# All integrals use composite Gauss-Legendre on geometric panels.
import sys, json, math
import numpy as np
from scipy.optimize import brentq, minimize_scalar

NG = int(__import__('os').environ.get('NG', 24))
XG, WG = np.polynomial.legendre.leggauss(NG)


def gl(f, edges):
    a, b = edges[:-1, None], edges[1:, None]
    x = 0.5 * (a + b) + 0.5 * (b - a) * XG
    return float(np.sum(0.5 * (b - a) * WG * f(x)))


def K(t):
    t = np.asarray(t, float)
    a = t / 2.0
    out = np.zeros_like(t)
    ok = t < 2.0
    a = a[ok]
    # theta panels: geometric around the peak at theta ~ sqrt(a)
    r = np.sqrt(a / (1 - a))
    base = np.concatenate([[0.0], np.geomspace(1e-3, 1e3, 31)])
    th = np.minimum(np.arcsin(np.minimum(r[:, None] * base[None, :], 1.0)), math.pi / 2)
    th = np.concatenate([th, np.full((len(a), 1), math.pi / 2)], axis=1)
    lo, hi = th[:, :-1, None], th[:, 1:, None]
    x = 0.5 * (lo + hi) + 0.5 * (hi - lo) * XG
    s2 = np.sin(x) ** 2
    S = a[:, None, None] + (1 - a[:, None, None]) * s2
    v = np.sum(0.5 * (hi - lo) * WG * s2 / (S * S * np.sqrt(1 + S)), axis=(1, 2))
    out[ok] = 2 * math.sqrt(2) * (1 - a) * v
    return out


def integ(gam, d, lo, hi):
    """int_lo^hi g^(1/2-gam) K(g+d) dg"""
    hi = min(hi, 2.0 - d)
    if hi <= lo:
        return 0.0
    if lo == 0:
        edges = np.concatenate([[0.0], hi * 2.0 ** -np.arange(60, -1, -1)])
    else:
        n = max(1, int(math.ceil(math.log2(hi / lo))))
        edges = np.geomspace(lo, hi, n + 1)
    f = lambda g: g ** (0.5 - gam) * K((g + d).ravel()).reshape(g.shape)
    return gl(f, edges)


class Model:
    def __init__(self, gam, d):
        self.g, self.d = gam, d
        self.D0 = integ(gam, 0.0, 0.0, 2.0)
        self.N0 = integ(gam, d, 0.0, 2.0)
        self.T0 = self.N0 / self.D0

    def AB(self, x):
        return integ(self.g, 0.0, 0.0, x), integ(self.g, self.d, 0.0, x)

    def rise(self, x):
        """T_d(x)/T_d(0) - 1 computed from the removed parts only"""
        A, B = self.AB(x)
        a, b = A / self.D0, B / self.N0
        return (a - b) / (1.0 - a)

    def T(self, x):
        A, B = self.AB(x)
        return (self.N0 - B) / (self.D0 - A)

    def slope_sign(self, x):
        # dT/dx has the sign of T(x) - f_d(x), f_d = K(x+d)/K(x)
        return self.T(x) - K([x + self.d])[0] / K([x])[0]

    def peak(self):
        hi = 2.0 - self.d
        xs = np.geomspace(1e-9, hi * 0.9999, 300)
        sg = [self.slope_sign(x) for x in xs]
        ch = [i for i in range(len(xs) - 1) if (sg[i] > 0) != (sg[i + 1] > 0)]
        xp = brentq(self.slope_sign, xs[ch[0]], xs[ch[0] + 1], xtol=1e-15, rtol=1e-13)
        return xp, len(ch)

    def back(self, xp):
        hi = 2.0 - self.d
        return brentq(self.rise, xp, hi * 0.999, xtol=1e-15, rtol=1e-13)


def table():
    out = []
    for d in (1.0, 1.44):
        for gam in (-0.5, -1.0, -1.5, -2.0):
            m = Model(gam, d)
            xp, nch = m.peak()
            out.append(dict(gamma=gam, u=math.sqrt(d), T0=m.T0, x_peak=xp,
                            max_rise=m.rise(xp), x_back=m.back(xp), sign_changes=nch))
            print(json.dumps(out[-1]), flush=True)
    return out


def scan():
    """max relative rise over x for a grid of thresholds d>=1 and slopes gamma<=-1/2"""
    res = []
    # (rises below ~1e-12 are not resolved in double precision, so the grid stops earlier
    #  for steeper slopes)
    for gam, ds in ((-0.5, (1.0, 1.1, 1.2, 1.3, 1.44, 1.6, 1.8, 1.95)),
                    (-0.75, (1.0, 1.1, 1.2, 1.3, 1.44, 1.6, 1.8)),
                    (-1.0, (1.0, 1.1, 1.2, 1.3, 1.44, 1.6)),
                    (-1.5, (1.0, 1.1, 1.2, 1.3, 1.44))):
        for d in ds:
            # optional subset, e.g. ONLY="-1.5:1.2" (used to run grid points in parallel)
            only = __import__('os').environ.get('ONLY')
            if only and only != f'{gam}:{d}':
                continue
            m = Model(gam, d)
            xp, nch = m.peak()
            res.append(dict(gamma=gam, d=d, max_rise=m.rise(xp), x_peak=xp, sign_changes=nch))
            print(json.dumps(res[-1]), flush=True)
    return res


def logconcave():
    """grid check that log f_d(g) = log K(g+d) - log K(g) has decreasing slopes"""
    res = []
    for d in (1.0, 1.2, 1.44, 1.8):
        g = np.geomspace(1e-6, (2 - d) * (1 - 1e-6), 4001)
        lf = np.log(K(g + d)) - np.log(K(g))
        s2 = np.diff(np.diff(lf) / np.diff(g))
        res.append(dict(d=d, n_increasing_slopes=int(np.sum(s2 > 0)), max_slope_change=float(s2.max())))
        print(json.dumps(res[-1]), flush=True)
    return res


def misc():
    o = {}
    m = Model(-1.0, 1.0)
    o['g-1_u1_T0'] = m.T0
    xp, _ = m.peak()
    o['g-1_u1_Tpeak'] = m.T(xp)
    o['g-1_u1_T(0.5)'] = m.T(0.5)
    o['g-1_u1_T0-T(0.1)'] = m.T0 - m.T(0.1)
    o['g-1_eps(0.1)'] = integ(-1.0, 0.0, 0.0, 0.1) / m.D0
    # stepped taper counterexample: h=1 on a in [0.25,1], 0.001 on (1,1000], 0 beyond
    def stepT(s):
        segs = [(1.0, s / 1.0, s / 0.25), (0.001, s / 1000.0, s / 1.0)]
        num = sum(w * integ(-1.0, 1.0, lo, min(hi, 2.0)) for w, lo, hi in segs if lo < 2)
        den = sum(w * integ(-1.0, 0.0, lo, min(hi, 2.0)) for w, lo, hi in segs if lo < 2)
        return num / den
    o['step_T(s=1)'] = stepT(1.0)
    o['step_T(s=2)'] = stepT(2.0)
    o['step_ratio'] = o['step_T(s=2)'] / o['step_T(s=1)']
    # median of u for gamma=-1/2
    gam = -0.5
    def med(x):
        den = integ(gam, 0.0, x, 2.0)
        return brentq(lambda u: integ(gam, u * u, x, 2.0) / den - 0.5, 0.3, 0.9, xtol=1e-13)
    o['median_x0'] = med(0.0)
    xs = np.linspace(0.0, 1.0, 21)
    ms = [med(x) for x in xs]
    i = int(np.argmax(ms))
    r = minimize_scalar(lambda x: -med(x), bounds=(xs[max(i - 1, 0)], xs[min(i + 1, 20)]),
                        method='bounded', options=dict(xatol=1e-9))
    o['median_max'] = -r.fun
    o['median_argmax_x'] = r.x
    # circular orbits, gamma=-2, x=0.5: removed weight fraction
    o['circ_eps_g-2_x0.5'] = (math.asin(0.5) - 0.5 * math.sqrt(0.75)) / (math.pi / 2)
    o['circ_formula'] = 1 / 3 - math.sqrt(3) / (2 * math.pi)
    for k, v in o.items():
        print(k, repr(v), flush=True)
    return o


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'table'
    r = {'table': table, 'scan': scan, 'misc': misc, 'logconcave': logconcave}[what]()
    if len(sys.argv) > 2:
        json.dump(r, open(sys.argv[2], 'w'), indent=1)
