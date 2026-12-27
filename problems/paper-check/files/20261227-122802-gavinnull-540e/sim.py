"""Independent check of Chen-Huang-Liu-Xia, Mathematics 2019, 7, 559, Sec. 5.
Error dynamics from Thm 1/3 (with the controller cancelling all terms):
    D^alpha e_i = -e_i - k * e_i^p,  i = 1,2,3   (Caputo, decoupled)
e^p for e<0 is taken as sign(e)|e|^p (paper does not define it). Corrected ABM/GL
samples stay >0, but ABM *predictor* values can be slightly negative; the run with
the negative power contribution replaced by 0 is printed for comparison.
Methods: (1) Diethelm-Ford-Freed ABM predictor-corrector (paper's ref [44]);
         (2) implicit Gruenwald-Letnikov (first order), solved by bisection.
Controls: k=0 vs exact Mittag-Leffler; alpha=1 vs closed form.
Also: full Lorenz drive/response with controller (27) as printed vs corrected.
"""
import sys
import numpy as np
from math import gamma, log
import mpmath as mp

k, p = 0.6, 0.9
e0 = np.array([0.6, 2.2, 2.8])  # x2+x1, y2+y1, z2+z1 at t=0
H0 = float((e0 ** 2).sum())


def f_err(e, kk=k):
    return -e - kk * np.sign(e) * np.abs(e) ** p


def T_paper(a, V0=H0):
    inner = V0 ** (a - (1 + p) / 2) * gamma(2) / (k * gamma(2 + a)) \
        * gamma((1 - p) / 2) * gamma(1 + a) / gamma(a + (1 - p) / 2)
    return inner ** (1 / a)


def f_err_zero(e, kk=k):
    # alternative convention: power term set to 0 for e<0
    return -e - kk * np.maximum(e, 0.0) ** p


def abm(f, y0, a, h, tend, neg=None):
    """Diethelm-Ford-Freed predictor-corrector for 0<a<=1, vector y.
    If neg is a list, count of predictor components <0 is appended per step."""
    N = int(round(tend / h))
    y = np.zeros((N + 1, len(y0)))
    F = np.zeros_like(y)
    y[0] = y0
    F[0] = f(y0)
    c1 = h ** a / gamma(a + 1)
    c2 = h ** a / gamma(a + 2)
    jj = np.arange(N + 1, dtype=float)
    for n in range(N):
        j = jj[: n + 1]
        b = (n + 1 - j) ** a - (n - j) ** a
        yp = y0 + c1 * (b @ F[: n + 1])
        if neg is not None:
            neg.append(int((yp < 0).sum()))
        aw = (n - j + 2) ** (a + 1) + (n - j) ** (a + 1) - 2 * (n - j + 1) ** (a + 1)
        aw[0] = n ** (a + 1) - (n - a) * (n + 1) ** a
        y[n + 1] = y0 + c2 * (aw @ F[: n + 1] + f(yp))
        F[n + 1] = f(y[n + 1])
    return np.linspace(0, N * h, N + 1), y


def gl_implicit(y0, a, h, tend, kk=k):
    N = int(round(tend / h))
    w = np.ones(N + 1)
    for j in range(1, N + 1):
        w[j] = w[j - 1] * (1 - (a + 1) / j)
    y = np.zeros((N + 1, len(y0)))
    y[0] = y0
    ha = h ** a
    for n in range(1, N + 1):
        # sum_{j=0}^{n} w_j (y_{n-j}-y0) = h^a f(y_n)
        hist = w[1: n + 1][::-1] @ (y[:n] - y0)   # j=1..n -> y_{n-1}..y_0
        # solve (y - y0) + hist = ha * f(y) componentwise, g increasing in y
        lo = np.full(len(y0), -10.0)
        hi = np.full(len(y0), 10.0)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            g = (mid - y0) + hist - ha * f_err(mid, kk)
            hi = np.where(g > 0, mid, hi)
            lo = np.where(g > 0, lo, mid)
        y[n] = 0.5 * (lo + hi)
    return np.linspace(0, N * h, N + 1), y


def ml_neg_tpow(a_str, t_str, dps=80):
    """E_a(-t^a) with a and the argument built in mpmath precision
    (float gamma arguments lose ~1e-8 to cancellation)."""
    mp.mp.dps = dps
    a = mp.mpf(a_str)
    z = -(mp.mpf(t_str) ** a)
    s, n = mp.mpf(0), 0
    while True:
        t = z ** n / mp.gamma(a * n + 1)
        s += t
        if n > 20 and abs(t) < mp.mpf(10) ** (-40):
            break
        n += 1
    return float(s)


def at(t, y, T):
    i = int(np.argmin(np.abs(t - T)))
    return t[i], y[i]


def main():
    print("H(0) =", H0, " V(0)=H/2 =", H0 / 2)
    print("Integer T, V0=H0:", H0 ** ((1 - p) / 2) / (k * (1 - p)),
          " V0=H0/2:", (H0 / 2) ** ((1 - p) / 2) / (k * (1 - p)))
    for a in (1.0, 0.96, 0.9, 0.8):
        print("Eq.(32) T(alpha=%.2f): V0=H0 %.4f  V0=H0/2 %.4f  exponent %.3f"
              % (a, T_paper(a), T_paper(a, H0 / 2), a - (1 + p) / 2))

    # control 1: alpha=1 closed form. w=e^(1-p): w'=-(1-p)(k+w)
    w0 = e0 ** (1 - p)
    tz = np.log(1 + w0 / k) / (1 - p)
    print("alpha=1 exact zero-hitting times:", tz)
    for h in (0.01, 0.001):
        t, y = abm(f_err, e0, 1.0, h, 12.0)
        exact = np.maximum((w0 + k) * np.exp(-(1 - p) * 5.0) - k, 0) ** (1 / (1 - p))
        print(" ABM alpha=1 h=%g: e(5)=%s exact=%s  e(11)=%s"
              % (h, at(t, y, 5.0)[1], exact, at(t, y, 11.0)[1]))

    # control 2: k=0 linear, exact e0*E_a(-t^a)
    for a in (0.96, 0.9):
        ex = ml_neg_tpow(str(a), "19")
        t, y = abm(lambda e: -e, e0[:1], a, 0.005, 19.0)
        t2, y2 = gl_implicit(e0[:1], a, 0.005, 19.0, kk=0.0)
        print(" k=0 alpha=%.2f e1(19): exact %.6e ABM %.6e GL %.6e"
              % (a, e0[0] * ex, y[-1, 0], y2[-1, 0]))

    # main: fractional error system at t=T
    for a in (0.96, 0.9):
        T = T_paper(a)
        print("alpha=%.2f  T=%.8f  (values below are at the grid point nearest T)" % (a, T))
        for h in (0.01, 0.005, 0.0025, 0.001):
            neg = []
            t, y = abm(f_err, e0, a, h, 30.0, neg)
            tT, yT = at(t, y, T)
            _, y30 = at(t, y, 30.0)
            print("  ABM h=%-6g t=%.4f e=%s  |e|=%.4e  e(30)=%s  min=%.3e  neg.predictors=%d"
                  % (h, tT, np.array2string(yT, precision=5), np.linalg.norm(yT),
                     np.array2string(y30, precision=5), y.min(), sum(neg)))
            if sum(neg):
                tz, yz = abm(f_err_zero, e0, a, h, 30.0)
                print("      same, negative power term -> 0: |e|=%.8e (signed %.8e)"
                      % (np.linalg.norm(at(tz, yz, T)[1]), np.linalg.norm(yT)))
        for h in (0.01, 0.005, 0.0025):
            t, y = gl_implicit(e0, a, h, T + 0.01)
            tT, yT = at(t, y, T)
            print("  GL  h=%-6g t=%.4f e=%s  |e|=%.4e  min=%.3e"
                  % (h, tT, np.array2string(yT, precision=5), np.linalg.norm(yT), y.min()))
        # alpha=1 for comparison at same time
    t, y = abm(f_err, e0, 1.0, 0.001, 20.0)
    print("alpha=1 ABM h=0.001 e(18.9501)=", at(t, y, 18.9501)[1])

    # full Lorenz with controller (27): printed vs corrected; sigma1=sigma etc.
    s, r, g = 26.0, 22.0, 8.0 / 3.0

    def full(printed):
        def F(X):
            x1, y1, z1, x2, y2, z2 = X
            e1, e2, e3 = x2 + x1, y2 + y1, z2 + z1
            pw = lambda e: np.sign(e) * abs(e) ** p
            if printed:
                u1 = -s * y2 + s * x2 - s * y1 + s * x2 - e1 - k * pw(e1)
                u3 = -x2 * y2 - x1 * y1 + g * z2 + g * z2 - e3 - k * pw(e3)
            else:
                u1 = -s * y2 + s * x1 - s * y1 + s * x2 - e1 - k * pw(e1)
                u3 = -x2 * y2 - x1 * y1 + g * z2 + g * z1 - e3 - k * pw(e3)
            u2 = x2 * z2 + x1 * z1 - r * x2 - r * x1 - k * pw(e2)
            return np.array([s * (y1 - x1), r * x1 - x1 * z1 - y1, x1 * y1 - g * z1,
                             s * (y2 - x2) + u1, r * x2 - x2 * z2 - y2 + u2,
                             x2 * y2 - g * z2 + u3])
        return F

    X0 = np.array([0.1, 0.6, 0.9, 0.5, 1.6, 1.9])
    for a in (0.96,):
        T = T_paper(a)
        for printed in (False, True):
            def Fv(Y, FF=full(printed)):
                return FF(Y)
            t, Y = abm(Fv, X0, a, 0.005, T + 0.01)
            _, YT = at(t, Y, T)
            E = YT[:3] + YT[3:]
            print("full Lorenz alpha=%.2f controller(27) %s: e(T)=%s  max|e|=%.3e"
                  % (a, "printed" if printed else "corrected",
                     np.array2string(E, precision=5),
                     np.abs(Y[:, :3] + Y[:, 3:]).max()))


if __name__ == "__main__":
    main()
