# Deterministic 3-D orbit-element quadrature (no Monte Carlo, no isotropy assumption).
# Integrates over eccentricity e, eccentric anomaly E (time weight 1 - e cos E), and the
# line of sight n = (mu, sqrt(1-mu^2) cos phi, sqrt(1-mu^2) sin phi) in the frame
# (r_hat, in-plane normal, orbit normal); mu = cos(beta).  The phi average of the
# indicator u^2 > d is done analytically (cos phi has the arcsine law).
# Expectations are E[g^(-1-gamma) 1(g>=x) (P)] under the chosen e law; the cut.py
# integrals equal these times pi/2 (Z_R = int_0^2 R^1.5 sqrt(2-R) dR = pi/2).
# Usage: python orbit3d.py N   (N = base number of Gauss nodes; run N and 2N)
import sys
import numpy as np

leg = {}


def gl(a, b, n):
    if n not in leg:
        leg[n] = np.polynomial.legendre.leggauss(n)
    t, w = leg[n]
    return 0.5 * (b - a) * t + 0.5 * (b + a), 0.5 * (b - a) * w


def panels(a, b, cuts, n):
    pts = sorted(set([a, b] + [c for c in cuts if a < c < b]))
    xs, ws = [], []
    for lo, hi in zip(pts[:-1], pts[1:]):
        x, w = gl(lo, hi, n)
        xs.append(x); ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


def expect(gam, x, ds, elaw, e_lo, e_hi, n, timew=True):
    """returns D, [N_d for d in ds]"""
    ecuts = [c for c in (0.5, 0.9, 0.99, 0.999, 0.9999) if e_lo < c < e_hi]
    es, wes = panels(e_lo, e_hi, ecuts, max(8, n // 8))
    D = 0.0
    Ns = np.zeros(len(ds))
    for e, we in zip(es, wes):
        pe = 2 * e if elaw == "thermal" else 1.0
        # E range: r = 1 - e cos E >= x
        if 1 - e >= x:
            Elo = 0.0
        else:
            c = (1 - x) / e
            if c <= -1:
                continue
            Elo = float(np.arccos(min(1.0, c)))
        sc = np.sqrt(2 * (1 - e)) + 1e-15
        cuts = [Elo + k * sc for k in (0.3, 1, 3, 10)] + [Elo + 0.3, Elo + 1.0]
        E, wE = panels(Elo, np.pi, cuts, n)
        r = 1 - e * np.cos(E)
        v2 = 2 / r - 1
        den = np.sqrt(1 - (e * np.cos(E)) ** 2)
        cpsi = e * np.sin(E) / den
        spsi = np.sqrt(1 - e * e) / den
        tw = r if timew else np.ones_like(r)
        # beta in [beta0, pi/2], sin(beta0) = x / r
        b0 = np.arcsin(np.minimum(1.0, x / r))
        tb, wb = leg.setdefault(2 * n, np.polynomial.legendre.leggauss(2 * n))
        B = b0[:, None] + (np.pi / 2 - b0[:, None]) * 0.5 * (tb[None, :] + 1)
        WB = (np.pi / 2 - b0[:, None]) * 0.5 * wb[None, :]
        g = r[:, None] * np.sin(B)
        w = (we * pe / np.pi) * (wE * tw)[:, None] * WB * np.sin(B) * g ** (-1 - gam)
        D += w.sum()
        A = np.cos(B) * cpsi[:, None]
        Bc = np.sin(B) * spsi[:, None]
        for i, d in enumerate(ds):
            c2 = 1 - d / (v2[:, None] * g)
            c = np.sqrt(np.clip(c2, 0, None))
            with np.errstate(divide="ignore", invalid="ignore"):
                lo = np.clip((-c - A) / Bc, -1, 1)
                hi = np.clip((c - A) / Bc, -1, 1)
                P = (np.arccos(lo) - np.arccos(hi)) / np.pi
            P = np.where(Bc > 0, P, (np.abs(A) < c).astype(float))
            P = np.where(c2 > 0, P, 0.0)
            Ns[i] += (w * P).sum()
    return D, Ns


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    print("base nodes n =", n)
    # positive control: full thermal, gamma=-0.5 and -1, against cut.py (T values, E[g^-1-gam] = cut D0 * 2/pi)
    for gam in (-0.5, -1.0):
        for x in (0.0, 0.05):
            D, Ns = expect(gam, x, [1.0, 1.44], "thermal", 0.0, 1.0, n)
            print("full thermal 3D  gamma=%g x=%g  E[w]=%.10f  T_1=%.10f  T_1.44=%.10f" % (gam, x, D, Ns[0] / D, Ns[1] / D))
    D, Ns = expect(-1.5, 0.0, [1.0], "thermal", 0.0, 1.0, n)
    print("full thermal 3D  E[g^+0.5]=%.10f" % D)
    # slice e in (0.999, 1] with weight 2e (to be subtracted from the full thermal)
    for (x, d) in ((0.0, 1.0), (0.05, 1.0), (0.0, 1.44), (0.0075, 1.44)):
        D, Ns = expect(-0.5, x, [d], "thermal", 0.999, 1.0, n)
        print("slice gamma=-0.5 x=%g d=%g  D_s=%.12e  N_s=%.12e" % (x, d, D, Ns[0]))
    # negative controls
    D, Ns = expect(-0.5, 0.0, [1.0], "uniform", 0.0, 1.0, n)
    print("uniform e, gamma=-0.5, x=0: T_1 = %.8f" % (Ns[0] / D))
    D, Ns = expect(-1.0, 0.0, [1.0], "thermal", 0.0, 1.0, n, timew=False)
    print("thermal, no time weight R, gamma=-1, x=0: T_1 = %.8f" % (Ns[0] / D))
