"""Independent rebuild of the HTS weighting-function matrix of
Appl. Sci. 2022, 12, 5822, Eqs. (1)-(2), and its thresholded pseudo-inverse
resolution (influence) matrix M+ M, Section 2.1 and Section 3 (2.6 % threshold).

Usage: python hts_resolution.py
Geometry options:
  'B' (default, consistent with Fig. 6a notches): separation of the two lines of
      sight at range z is |s(1-z/L) - b z/L| (crossing) or s(1-z/L) + b z/L
      (non-crossing), i.e. Delta-theta = (s +/- b)/L depends on s.
  'A' (literal, Delta-theta = b/L fixed): |s - z b/L| and s + z b/L.
"""
import sys
import numpy as np

L = 511.0
b = 0.11
z = np.arange(0, 1023) * 0.5           # 0 ... 511 m, 1023 points (Sec. 2.1)
s_cross = np.arange(22) * 0.3509 / 21  # 0 ... 35.09 cm, 1.67 cm steps
s_non = s_cross[1:]                    # 1.67 ... 35.09 cm

# quadrature: u = sin(phi), phi in [0, pi/2]; theta in [0, pi] (symmetric)
nphi, nth = 400, 256
xg, wg = np.polynomial.legendre.leggauss(nphi)
phi = (xg + 1) * np.pi / 4
wphi = wg * np.pi / 4
u = np.sin(phi)
wu = wphi * np.cos(phi)
K = u * np.arccos(u) - u**2 * (3 - 2 * u**2) * np.sqrt(1 - u**2)
th = (np.arange(nth) + 0.5) * np.pi / nth
wth = np.full(nth, np.pi / nth) * 2.0   # x2 for [0, 2pi]
PRE = 2.91 * (16 / np.pi) ** 2


def F(w, c):
    """Double integral of Eq.(1) braces, w = 1 - z/L, c = separation / D."""
    a = (u * w)[:, None]
    ct = np.cos(th)[None, :]
    br = np.abs(a) ** (5 / 3) - 0.5 * np.abs(a**2 + c**2 + 2 * a * c * ct) ** (5 / 6) \
        - 0.5 * np.abs(a**2 + c**2 - 2 * a * c * ct) ** (5 / 6)
    return np.einsum('i,i,ij,j->', wu, K, br, wth)


def row(s, D, crossing, geom):
    out = np.empty(z.size)
    for i, zi in enumerate(z):
        w = 1 - zi / L
        if geom == 'B':
            sep = abs(s * w - b * zi / L) if crossing else s * w + b * zi / L
        else:
            sep = abs(s - zi * b / L) if crossing else s + zi * b / L
        out[i] = -PRE * D ** (-1 / 3) * F(w, sep / D)
    return out


def build(D, geom):
    rows = [row(s, D, True, geom) for s in s_cross] + [row(s, D, False, geom) for s in s_non]
    return np.array(rows)


def analyse(M, label, frac=0.026):
    U, S, Vt = np.linalg.svd(M, full_matrices=False)
    k = int(np.sum(S >= frac * S[0]))
    R = Vt[:k].T @ Vt[:k]
    one = R @ np.ones(z.size)
    res = {'label': label, 'smax': S[0], 'kept': k}
    for zmax in (200, 300, 350):
        m = z <= zmax
        res['ripple_0_%d' % zmax] = np.max(np.abs(one[m] - 1))
    # synthetic step: 1 on [0,255.5), 2 on [255.5,511]
    x = np.where(z < 255.5, 1.0, 2.0)
    xr = R @ x
    for lo, hi in ((0, 300), (20, 350), (20, 511)):
        m = (z >= lo) & (z <= hi)
        res['slope_true_%d_%d' % (lo, hi)] = np.polyfit(z[m], x[m], 1)[0]
        res['slope_rec_%d_%d' % (lo, hi)] = np.polyfit(z[m], xr[m], 1)[0]
    return res, one, S


if __name__ == '__main__':
    out = []
    # z = 0 values for D fit vs Fig. 6 (crossing, s = 1.67, 3.34, 5.01, 35.09 cm)
    for D in (0.010, 0.0118, 0.0146, 0.0163, 0.0167, 0.020):
        v = [-PRE * D ** (-1 / 3) * F(1.0, s / D) for s in s_cross[[1, 2, 3, 21]]]
        print('D=%.4f z=0 f(s=1.67,3.34,5.01,35.09cm) = %s ratio1/21=%.3f' %
              (D, np.round(v, 2), v[0] / v[3]))
    for D in (0.0163, 0.0118):
        for geom in ('B', 'A'):
            M = build(D, geom)
            # notch check
            if geom == 'B':
                notch = [z[np.argmin(M[j, :900])] for j in (1, 2, 3, 21)]
            else:
                notch = [z[np.argmin(M[j])] for j in (1, 2, 3, 6)]
            res, one, S = analyse(M, 'D=%.4f geom=%s' % (D, geom))
            res['notches_m'] = notch
            print(res)
            if D == 0.0163 and geom == 'B':
                np.savetxt('constant_profile_D0163_B.txt',
                           np.c_[z[::10], one[::10]], fmt='%.4f',
                           header='z_m  (M+M 1)  D=1.63cm geometry B, 2.6% threshold')
            # threshold sensitivity
            for frac in (0.01, 0.05):
                r2, _, _ = analyse(M, 'D=%.4f geom=%s frac=%.2f' % (D, geom, frac), frac)
                print('   ', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r2.items()})
