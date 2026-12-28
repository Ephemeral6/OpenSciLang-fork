# e in (0.999,1] slice (weight 2e) for trunc.py, at a chosen resolution.
# mode "plain": orbit3d.expect as is.  mode "kink": same integrand, but the numerator's
# beta integral starts at the analytic boundary of u^2 > d, sin(beta*) = d / (2 - r)
# (u^2 <= v^2 g = (2 - r) sin(beta)), which removes the main kink from the beta nodes.
# Usage: python slice.py N x d [plain|kink] [elaw e_lo e_hi gamma]
import sys
import numpy as np
from orbit3d import expect, panels, leg


def expect_kink(gam, x, d, elaw, e_lo, e_hi, n):
    ecuts = [c for c in (0.5, 0.9, 0.99, 0.999, 0.9999, 0.99999) if e_lo < c < e_hi]
    es, wes = panels(e_lo, e_hi, ecuts, max(8, n // 8))
    tb, wb = leg.setdefault(2 * n, np.polynomial.legendre.leggauss(2 * n))
    D = N = 0.0
    for e, we in zip(es, wes):
        pe = 2 * e if elaw == "thermal" else 1.0
        if 1 - e >= x:
            Elo = 0.0
        else:
            c = (1 - x) / e
            if c <= -1:
                continue
            Elo = float(np.arccos(min(1.0, c)))
        sc = np.sqrt(2 * (1 - e)) + 1e-15
        cuts = [Elo + k * sc for k in (0.3, 1, 3, 10)] + [Elo + 0.3, Elo + 1.0]
        if 1 - e < 2 - d < 1 + e:          # r = 2 - d: beyond it u^2 > d is impossible
            cuts.append(float(np.arccos((1 - (2 - d)) / e)))
        E, wE = panels(Elo, np.pi, cuts, n)
        r = 1 - e * np.cos(E)
        v2 = 2 / r - 1
        den = np.sqrt(1 - (e * np.cos(E)) ** 2)
        cpsi = e * np.sin(E) / den
        spsi = np.sqrt(1 - e * e) / den
        base = (we * pe / np.pi) * wE * r
        for part in ("D", "N"):
            b0 = np.arcsin(np.minimum(1.0, x / r))
            if part == "N":
                b0 = np.maximum(b0, np.arcsin(np.minimum(1.0, d / (2 - r))))
            B = b0[:, None] + (np.pi / 2 - b0[:, None]) * 0.5 * (tb[None, :] + 1)
            WB = (np.pi / 2 - b0[:, None]) * 0.5 * wb[None, :]
            g = r[:, None] * np.sin(B)
            w = base[:, None] * WB * np.sin(B) * g ** (-1 - gam)
            if part == "D":
                D += w.sum()
                continue
            A = np.cos(B) * cpsi[:, None]
            Bc = np.sin(B) * spsi[:, None]
            c = np.sqrt(np.clip(1 - d / (v2[:, None] * g), 0, None))
            with np.errstate(divide="ignore", invalid="ignore"):
                lo = np.clip((-c - A) / Bc, -1, 1)
                hi = np.clip((c - A) / Bc, -1, 1)
                P = (np.arccos(lo) - np.arccos(hi)) / np.pi
            P = np.where(Bc > 0, P, (np.abs(A) < c).astype(float))
            N += (w * P).sum()
    return D, N


n, x, d = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
mode = sys.argv[4] if len(sys.argv) > 4 else "plain"
elaw, e_lo, e_hi, gam = "thermal", 0.999, 1.0, -0.5
if len(sys.argv) > 5:
    elaw, e_lo, e_hi, gam = sys.argv[5], float(sys.argv[6]), float(sys.argv[7]), float(sys.argv[8])
if mode == "kink":
    D, N = expect_kink(gam, x, d, elaw, e_lo, e_hi, n)
else:
    D, Ns = expect(gam, x, [d], elaw, e_lo, e_hi, n)
    N = Ns[0]
tag = "slice" if (e_lo, e_hi) == (0.999, 1.0) else "range e=[%g,%g] %s" % (e_lo, e_hi, elaw)
print("%s gamma=%g x=%s d=%s  D_s=%.12e  N_s=%.12e  T=%.10f  (%s, n=%d)" % (
    tag, gam, sys.argv[2], sys.argv[3], D, N, N / D, mode, n))
