"""Own semi-analytic check of wide-cutoff (thermal f(e)=2e, a=GM=1).

Derivation (own): at fixed a the thermal ensemble with uniform mean anomaly is the
microcanonical ensemble on one energy shell, so r=R has density ~ R^2 sqrt(2/R-1) on (0,2)
and the velocity direction is isotropic and independent of position.  With isotropic line
of sight, S=sin(psi) has density S/sqrt(1-S^2), mu=|cos(velocity,LOS)| ~ U(0,1) independent.
u^2 = v_perp^2 s = (2/R-1)(1-mu^2) R S = (2S-g)(1-mu^2), g=RS.  P(1-mu^2>c)=sqrt(1-c).
Changing (R,S)->(g,S) gives numerator density g^(1/2-gamma) K(g+d) with
K(t)=int_{t/2}^1 sqrt(2S-t)/(S^2 sqrt(1-S^2)) dS  (constant factors cancel).
"""
import sys
import numpy as np
from scipy import integrate, optimize

# K(t): substitution S=(t/2)e^w, w=W(1-cos(pi v))/2, W=log(2/t); smooth in v.
NV = 400
xv, wv = np.polynomial.legendre.leggauss(NV)
xv = 0.5 * (xv + 1.0); wv = 0.5 * wv


def K(t):
    if t >= 2.0:
        return 0.0
    W = np.log(2.0 / t)
    w = W * (1 - np.cos(np.pi * xv)) / 2
    dw = W * np.pi / 2 * np.sin(np.pi * xv)
    S = np.exp(w - W)
    oneminusS = -np.expm1(w - W)
    f = np.sqrt(t * np.expm1(w)) / (S * np.sqrt(oneminusS * (1 + S)))  # dS = S dw
    return 2 / np.pi * np.sum(wv * f * dw)


def K_quad(t):
    a = np.arcsin(t / 2)
    r, _ = integrate.quad(lambda p: np.sqrt(max(2 * np.sin(p) - t, 0.0)) / np.sin(p) ** 2,
                          a, np.pi / 2, epsabs=0, epsrel=1e-13, limit=500)
    return 2 / np.pi * r


def I(gam, d, lo, hi):
    """int_lo^hi g^(1/2-gam) K(g+d) dg, hi clipped at 2-d."""
    hi = min(hi, 2.0 - d)
    if hi <= lo:
        return 0.0
    f = lambda g: g ** (0.5 - gam) * K(g + d) if g > 0 else 0.0
    pts = [p for p in (1e-6, 1e-4, 1e-2, 0.1) if lo < p < hi]
    r, _ = integrate.quad(f, lo, hi, epsabs=0, epsrel=1e-13, limit=1000, points=pts or None)
    return r


class Model:
    def __init__(self, gam, d):
        self.gam, self.d = gam, d
        self.N0 = I(gam, d, 0, 2)
        self.D0 = I(gam, 0, 0, 2)

    def T(self, x):
        return (self.N0 - I(self.gam, self.d, 0, x)) / (self.D0 - I(self.gam, 0, 0, x))

    def f(self, x):
        return K(x + self.d) / K(x)


def peak(m):
    T0 = m.N0 / m.D0
    # peak where f_d(x) = T_d(x); f_d increases from 0 at x=0
    xs = np.concatenate([np.geomspace(1e-6, 0.05, 60), np.linspace(0.05, 0.5, 46)[1:]])
    h = [m.f(x) - m.T(x) for x in xs]
    i = next(k for k in range(len(h)) if h[k] > 0)
    xp = optimize.brentq(lambda x: m.f(x) - m.T(x), xs[i - 1], xs[i], xtol=1e-12)
    # T(x)/T0-1 written with the small integrals over [0,x] to avoid cancellation
    nx, dx = I(m.gam, m.d, 0, xp) / m.N0, I(m.gam, 0, 0, xp) / m.D0
    rise = (dx - nx) / (1 - dx)
    xr = optimize.brentq(lambda x: m.T(x) - T0, xp * 1.0001, 1.0, xtol=1e-12)
    return T0, xp, rise, xr


def main():
    out = []
    p = lambda *a: (print(*a), out.append(" ".join(str(z) for z in a)))
    p("# K vectorized GL vs scipy quad")
    for t in (1e-5, 1e-3, 0.05, 0.5, 1.0, 1.5, 1.99):
        p("K", t, repr(K(t)), repr(K_quad(t)), "rel diff %.2e" % (K(t) / K_quad(t) - 1))
    p("# gamma d T0 x_peak max_rise x_return")
    for d in (1.0, 1.44):
        for gam in (-0.5, -1.0, -1.5, -2.0):
            m = Model(gam, d)
            T0, xp, rise, xr = peak(m)
            p("%5.2f %4.2f T0=%.7f xpeak=%.6f rise=%.5e xreturn=%.6f" % (gam, d, T0, xp, rise, xr))
            if gam == -1.0 and d == 1.0:
                p("   gamma=-1,d=1: T(peak)=%.7f T(0.5)=%.7f" % (m.T(xp), m.T(0.5)))
            if gam == -0.5 and d == 1.0:
                p("   gamma=-0.5,d=1: T(0.5)=%.7f" % m.T(0.5))
    # conditional fractions
    p("# P(u>1|g)=K(g+1)/K(g)")
    for g in (0.05, 0.2, 0.5, 0.8, 0.95):
        p("g=%.2f %.5f" % (g, K(g + 1) / K(g)))
    # step-h counterexample, gamma=-1 (weight g^0): a-density a^-1 h(a)
    num = 0.001 * I(-1, 1, 0.001, 1.0)
    den = 0.001 * I(-1, 0, 0.001, 1.0) + I(-1, 0, 1.0, 2.0)
    s1 = num / den
    s2 = I(-1, 1, 0.002, 2) / I(-1, 0, 0.002, 2)
    p("# step h: s=1 %.6f s=2 %.6f ratio %.2f" % (s1, s2, s2 / s1))
    # circular eps gamma=-2 x=0.5
    A = lambda S: (np.arcsin(S) - S * np.sqrt(1 - S * S)) / 2
    p("# circ eps quad %.10f closed %.10f" % (A(0.5) / A(1.0), 1 / 3 - np.sqrt(3) / (2 * np.pi)))
    # median, gamma=-0.5
    gam = -0.5
    D0 = I(gam, 0, 0, 2)

    def med(x):
        Dx = D0 - I(gam, 0, 0, x)
        F = lambda m_: (I(gam, m_ * m_, x, 2) / Dx) - 0.5
        return optimize.brentq(F, 0.3, 0.9, xtol=1e-11)
    m0 = med(0.0)
    p("# median gamma=-0.5 x=0: %.7f" % m0)
    grid = np.linspace(0.0, 0.6, 61)
    meds = [med(x) for x in grid]
    for x, mm in zip(grid[::5], meds[::5]):
        p("  x=%.2f median=%.6f" % (x, mm))
    k = int(np.argmax(meds))
    r = optimize.minimize_scalar(lambda x: -med(x), bounds=(grid[k - 1], grid[k + 1]),
                                 method="bounded", options={"xatol": 1e-7})
    p("# max median %.8f at x=%.5f rise %.4f%%" % (-r.fun, r.x, 100 * (-r.fun / m0 - 1)))
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
