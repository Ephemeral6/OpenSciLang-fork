#!/usr/bin/env python3
"""Float controls for win_cert.py (self-written, CC BY 4.0; not part of the proof).

1. Positive control: random members of family T (lam, h_k, lateral shifts s_k) outside the
   window W.  The energy per atom is computed by an independent direct 3-D lattice sum
   (cut-off radius RC, mean-field tail), and compared with the rigorous lower bound that
   win_cert.WinSolver gives on a small (lam, h) box containing the point.  The bound must
   not exceed the direct energy.  Also prints min over samples of E - T1.
2. Negative control: on a tiny box around the relaxed HCP point (inside W) the relaxed
   bound must be below T1, i.e. the window cannot be dropped.
usage: ctl_win.py NSAMPLE SEED
"""
import sys, math
import numpy as np
import win_cert as WC

T1 = -8.611063548223
RC = 12.0


def energy(lam, h, s):
    """direct sum, each pair once, per atom.  s: three lateral shifts in skew coords."""
    e1 = np.array([1.0, 0.0]); e2 = np.array([0.5, math.sqrt(3) / 2])
    sk = lambda v: v[0] * e1 + v[1] * e2
    x = [np.zeros(3)]
    x.append(np.r_[sk(s[0]), h[0]])
    x.append(np.r_[sk(s[0]) + sk(s[1]), h[0] + h[1]])
    v = np.sum(s, axis=0); v = v - np.round(v)        # c may be shifted by any vector of T
    c = np.r_[sk(v), sum(h)]
    a1 = np.r_[e1, 0.0]; a2 = np.r_[e2, 0.0]
    R = RC / lam
    nz = int(R / sum(h)) + 2
    # lateral reach: R plus the lateral drift of K*c (|K| <= nz) plus the intra-cell offsets
    dx = max(np.linalg.norm(x[j][:2] - x[i][:2]) for i in range(3) for j in range(3))
    nxy = int((R + nz * np.linalg.norm(c[:2]) + dx) / 0.86) + 3
    I, J, K = np.meshgrid(np.arange(-nxy, nxy + 1), np.arange(-nxy, nxy + 1), np.arange(-nz, nz + 1), indexing='ij')
    T = I.ravel()[:, None] * a1 + J.ravel()[:, None] * a2 + K.ravel()[:, None] * c
    tot = 0.0
    for i in range(3):
        for j in range(3):
            d = np.linalg.norm(T + x[j] - x[i], axis=1)
            d = d[(d > 1e-9) & (d <= R)] * lam
            tot += np.sum(d ** -12 - 2 * d ** -6)
    vol = abs(np.dot(np.cross(a1, a2), c)) * lam ** 3
    rho = 3 / vol
    tail = 3 * 0.5 * rho * 4 * math.pi * (-2) * RC ** -3 / 3      # r^-6 tail beyond RC, 3 atoms
    return (0.5 * tot + tail) / 3


def main():
    n, seed = int(sys.argv[1]), int(sys.argv[2])
    rng = np.random.default_rng(seed)
    S = WC.WinSolver(0.625, T1)
    worst = math.inf; gapmin = math.inf; k = 0
    while k < n:
        if k % 4 < 2:     # half of the samples just outside the faces of W
            lam = rng.uniform(0.955, 0.995)
            h = rng.uniform(0.75, 0.84, 3) / lam
        else:
            lam = rng.uniform(0.94, 1.01)
            h = rng.uniform(0.70, 0.95, 3) / lam
        box = [lam - 1e-4, lam + 1e-4] + sum(([hk - 2e-4, hk + 2e-4] for hk in h), [])
        pt = [lam, lam] + sum(([hk, hk] for hk in h), [])
        if WC.in_window(pt) or min(box[2::2]) < 0.625:   # sample point itself outside W
            continue
        hollow = np.array([1 / 3, 1 / 3]) * rng.choice([1, 2], 3)[:, None]
        s = hollow + rng.normal(0, 0.03 if k % 2 else 0.2, (3, 2))
        E = energy(lam, h, s)
        lb = S.box_lb(box)[0]
        worst = min(worst, E - lb); gapmin = min(gapmin, E - T1)
        k += 1
    print('positive control: %d samples outside W, min(E_direct - box bound) = %.3e (must be >= 0),'
          ' min(E_direct - T1) = %.4f' % (n, worst, gapmin))
    # negative control
    ls, hs = 0.971273859, 0.792930158 / 0.971273859
    box = [ls - 1e-6, ls + 1e-6] + [hs - 1e-6, hs + 1e-6] * 3
    lb = L2_box(S, box)
    print('negative control: box around relaxed HCP (inside W), relaxed bound %.9f vs T1 %.9f -> %s'
          % (lb, T1, 'below T1 (window needed)' if lb < T1 else 'ABOVE T1'))
    pv = S.box_lb1([ls, ls] + [hs, hs] * 3)[1]
    print('negative control: point value of the relaxed bound at relaxed HCP (zero-width box) %.9f' % pv)
    hcp_like = energy(ls, [hs] * 3, [[1 / 3, 1 / 3], [1 / 3, 1 / 3], [1 / 3, 1 / 3]])
    print('direct energy of the ABC (FCC) member at the same (lam,h): %.9f' % hcp_like)
    # tightness on the faces lam = 0.96, 0.99: ABC member with equal spacings, scanned
    B3 = [[1 / 3, 1 / 3]] * 3
    for lam in (0.96, 0.99):
        rows = []
        for ha in np.arange(0.70, 0.9001, 0.005):
            h = ha / lam
            rows.append((energy(lam, [h] * 3, B3), S.box_lb1([lam, lam] + [h, h] * 3)[1], ha))
        e = min(rows); r = min(rows, key=lambda t: t[1])
        print('face lam=%.2f: min direct E(ABC, equal h) = %.6f at lam*h = %.3f;'
              ' min relaxed bound (point value) = %.6f at lam*h = %.3f' % (lam, e[0], e[2], r[1], r[2]))


def L2_box(S, box):
    return WC.L2.Solver2.box_lb(S, box)[0]       # bypass the window test


if __name__ == '__main__':
    main()
