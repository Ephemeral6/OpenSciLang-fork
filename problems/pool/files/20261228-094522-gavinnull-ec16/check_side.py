"""Independent checks of the side tests in legacy-5c50814b3e31 (own derivation, own code, own seeds)."""
import math

import numpy as np
from scipy import integrate, optimize, stats


# [D] x: unit-variance OU with autocorrelation exp(-b|s|), b = 1/Tc.
#     y = first-order low-pass of x, impulse response a*exp(-a u), a = 1/tau_f.
#     C(l) = E[x(t) y(t+l)] = int_0^inf a e^{-a u} e^{-b|l-u|} du.  Normalisation by sd(y) does not depend on l.
def C_quad(l, a, b):
    f = lambda u: a * math.exp(-a * u) * math.exp(-b * abs(l - u))
    return integrate.quad(f, 0, l)[0] + integrate.quad(f, l, np.inf)[0]


def lstar_mine(a, b):
    # dC/dl = 0  ->  exp((a-b) l) = 2a/(a+b)
    return 1 / (a + b) if abs(a - b) < 1e-12 else math.log(2 * a / (a + b)) / (a - b)


print("[D/D2] tau_f = 1 s; closed form vs numerical argmax of the quadrature C(l)")
for tc in (0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 1e6):
    a, b = 1.0, 1.0 / tc
    num = optimize.minimize_scalar(lambda l: -C_quad(l, a, b), bounds=(1e-6, 5), method="bounded",
                                   options={"xatol": 1e-7}).x
    print("  Tc=%-8g closed %.4f s  numeric %.4f s  ln2/l* %.3f" % (tc, lstar_mine(a, b), num, math.log(2) / lstar_mine(a, b)))
print("  2 ln 2 = %.4f ; EKF max/min 3380/1600 = %.4f" % (2 * math.log(2), 3380 / 1600))

print("[D3] arithmetic only: L = 8.1*42 m = %.1f m; L/U:" % (8.1 * 42),
      ", ".join("U=%d -> %.1f s" % (u, 8.1 * 42 / u) for u in (5, 11, 13, 25)))


def ou(n, dt, tc, rng):
    r = math.exp(-dt / tc)
    e = rng.standard_normal(n) * math.sqrt(1 - r * r)
    x = np.empty(n)
    x[0] = 0.0
    for i in range(1, n):
        x[i] = r * x[i - 1] + e[i]
    return x


def ncc_lags(x, y, maxlag):
    """Eq. (2): overlap numerator, full-sample means and norms; lags -maxlag..maxlag."""
    xm, ym = x - x.mean(), y - y.mean()
    den = math.sqrt(np.sum(xm ** 2) * np.sum(ym ** 2))
    n = len(x)
    out = {}
    for k in range(-maxlag, maxlag + 1):
        out[k] = (np.sum(xm[: n - k] * ym[k:]) if k >= 0 else np.sum(xm[-k:] * ym[: n + k])) / den
    return out


def argmax_lag(x, y, maxlag):
    r = ncc_lags(x, y, maxlag)
    k = max(r, key=r.get)
    return k, r[k]


print("[E] Monte Carlo, my seeds: OU integrated at 0.0125 s, LPF tau=1 s, every 8th sample -> 10 Hz, 3000 s")
for tc in (2.0, 20.0):
    lp, ma = [], []
    for seed in range(5):
        rng = np.random.default_rng(1000 + seed)
        dtf = 0.0125
        n = int(3000 / dtf)
        x = ou(n, dtf, tc, rng)
        al = dtf / 1.0
        y = np.empty(n)
        y[0] = x[0]
        for i in range(1, n):
            y[i] = y[i - 1] + al * (x[i] - y[i - 1])
        xs, ys = x[::8], y[::8]
        lp.append(argmax_lag(xs, ys, 30)[0] * 0.1)
        w = 20
        m = np.convolve(xs, np.ones(w) / w)[: len(xs)]
        ma.append(argmax_lag(xs[w:], m[w:], 30)[0] * 0.1)
    print("  Tc=%g: LPF theory %.3f s, argmax over 5 seeds %s ; causal 2 s MA argmax %s (group delay 0.95 s)"
          % (tc, lstar_mine(1.0, 1 / tc), [round(v, 1) for v in lp], [round(v, 1) for v in ma]))

print("[F] affine distortion: x = 9 + 1.5*OU(Tc=10 s), dt 0.1 s, 6000 samples, shift d = 6 samples")
s2, rho6, bias = 1.5 ** 2, math.exp(-0.6 / 10), 0.3 * 9 + 8 - 9
print("  analytic RMSE, pure shift  = sqrt(2 s2 (1-rho)) = %.3f m/s" % math.sqrt(2 * s2 * (1 - rho6)))
print("  analytic RMSE, 0.3*shift+8 = sqrt(s2(1.09-0.6 rho) + 1.7^2) = %.3f m/s"
      % math.sqrt(s2 * (1.09 - 0.6 * rho6) + bias ** 2))
r1, r2, lags, rhos = [], [], set(), []
for seed in range(200):
    rng = np.random.default_rng(5000 + seed)
    x = 9 + 1.5 * ou(6000, 0.1, 10.0, rng)
    yh = np.concatenate([np.full(6, x[0]), x[:-6]])
    yb = 0.3 * yh + 8
    r1.append(math.sqrt(np.mean((yh - x) ** 2)))
    r2.append(math.sqrt(np.mean((yb - x) ** 2)))
    if seed < 20:
        k1, c1 = argmax_lag(x, yh, 30)
        k2, c2 = argmax_lag(x, yb, 30)
        lags.add((k1, k2))
        rhos.append((c1, c2))
r1, r2 = np.array(r1), np.array(r2)
print("  200 seeds: pure shift RMSE median %.3f, 5-95%% [%.3f, %.3f]; distorted median %.3f, 5-95%% [%.3f, %.3f]"
      % (np.median(r1), *np.percentile(r1, [5, 95]), np.median(r2), *np.percentile(r2, [5, 95])))
print("  fraction of seeds with distorted RMSE <= 1.870:", np.mean(r2 <= 1.870))
print("  argmax lag pairs (first 20 seeds):", lags, " min rho %.5f" % min(min(p) for p in rhos))
print("  identical R(l) for yh and 0.3*yh+8 (max abs diff over lags):",
      max(abs(ncc_lags(x, yh, 30)[k] - ncc_lags(x, yb, 30)[k]) for k in range(-30, 31)))

print("[G] P(u > 11.4) with sigma = 0.14 (0.75U + 5.6), Gaussian (external assumptions, arithmetic only)")
for U in (9, 11, 13, 15):
    s = 0.14 * (0.75 * U + 5.6)
    print("  U=%d sigma=%.3f P=%.3f" % (U, s, stats.norm.sf((11.4 - U) / s)))

print("[counterexample] x = 1,0,-1,0 twice; causal y_t = -x_{t-1} (x_{-1} = 0)")
x = np.array([1, 0, -1, 0, 1, 0, -1, 0], float)
y = -np.concatenate([[0.0], x[:-1]])
print("  y =", y.astype(int).tolist(), " R(-1), R(0), R(1) =",
      [round(v, 4) for k, v in sorted(ncc_lags(x, y, 1).items())])
