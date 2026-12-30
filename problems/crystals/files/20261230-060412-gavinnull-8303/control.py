"""Controls for smallgap.py (float, not part of the proof).

1. -2E of explicit two-site crystals by direct 3D summation (cutoff RC plus a
   continuum tail), compared with box_bound on a tiny box around the
   crystal's parameters: the bound must be >= the true value.
2. Reference energies: relaxed BCC-like and HCP/FCC values for orientation.
3. Random admissible crystals in the small-gap region: max of -2E found.
"""
import math
import sys

import numpy as np

import smallgap as sg


def score2(a, b, m, h, k, p, q, RC=14.0):
    """-2E = sum_{x in Lam\\0} w(|x|^2) + sum_{x in Lam} w(|x+t|^2).

    p, q are fractional in-plane coordinates (x, y) w.r.t. u, v."""
    A = math.sqrt(a * b - m * m)
    u = np.array([math.sqrt(a), 0, 0])
    v = np.array([m / math.sqrt(a), A / math.sqrt(a), 0])
    pv = p[0] * u + p[1] * v
    qv = q[0] * u + q[1] * v
    H = h + k
    w3 = pv + qv + np.array([0, 0, H])
    t = pv + np.array([0, 0, h])
    B = np.array([u, v, w3])
    n = int(RC / min(math.sqrt(a) * 0.8, H * 0.8)) + 3
    r = np.arange(-n, n + 1)
    I, J, K = np.meshgrid(r, r, r, indexing="ij")
    X = I.ravel()[:, None] * B[0] + J.ravel()[:, None] * B[1] + K.ravel()[:, None] * B[2]
    tot = 0.0
    dens = 1.0 / (A * H)                      # sites of one sublattice per volume
    for off, skip0 in ((np.zeros(3), True), (t, False)):
        Y = X + off
        s = (Y * Y).sum(1)
        if skip0:
            s = s[s > 1e-12]
        s = s[s < RC * RC]
        tot += (2 * s ** -3 - s ** -6).sum()
        tot += dens * 4 * math.pi * (2 / (3 * RC ** 3))   # continuum tail of 2 r^-6
    return tot, (np.sqrt(s.min()) if s.size else None)


def min_sq_dist(a, b, m, h, k, p, q):
    A = math.sqrt(a * b - m * m)
    u = np.array([math.sqrt(a), 0, 0])
    v = np.array([m / math.sqrt(a), A / math.sqrt(a), 0])
    pv = p[0] * u + p[1] * v
    qv = q[0] * u + q[1] * v
    H = h + k
    w3 = pv + qv + np.array([0, 0, H])
    t = pv + np.array([0, 0, h])
    r = np.arange(-4, 5)
    I, J, K = np.meshgrid(r, r, r, indexing="ij")
    X = I.ravel()[:, None] * u + J.ravel()[:, None] * v + K.ravel()[:, None] * w3
    s1 = (X * X).sum(1)
    off = (J.ravel() != 0) | (K.ravel() != 0)
    s_off = s1[off].min()                  # vectors independent of u
    s1 = s1[s1 > 1e-12].min()
    Y = X + t
    s2 = (Y * Y).sum(1).min()
    reduced = (s1 >= a - 1e-12) and (s_off >= b - 1e-12)
    return min(s1, s2), reduced


def tiny_box(a, b, m, h, k, e=1e-6):
    return ((a - e, a + e), (b - e, b + e), (max(0, m - e), m + e),
            (max(0, h - e), h + e), (k - e, k + e))


if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    cases = [
        # square plane a=b, centred steps: BCC-like (h = h' = a^(1/2)/2 is BCC)
        ("bcc-like h=0.54", 1.0, 1.0, 0.0, 0.54, 0.54, (0.5, 0.5), (0.5, 0.5)),
        ("bcc h=h'=0.5", 1.0, 1.0, 0.0, 0.5, 0.5, (0.5, 0.5), (0.5, 0.5)),
        ("rect h=0.54 h'=0.8", 0.95, 1.3, 0.0, 0.54, 0.8, (0.5, 0.5), (0.5, 0.5)),
        ("h=0 plane", 1.0, 1.6, 0.0, 0.0, 1.2, (0.5, 0.5), (0.5, 0.0)),
    ]
    print("case  -2E(direct)  bound(tiny box)  bound-(-2E)  min sq dist")
    for name, a, b, m, h, k, p, q in cases:
        sd, _ = min_sq_dist(a, b, m, h, k, p, q)
        val, _ = score2(a, b, m, h, k, p, q)
        bd, _ = sg.box_bound(tiny_box(a, b, m, h, k))
        print("%-22s %.6f  %.6f  %.6f  %.4f" % (name, val, bd, bd - val, sd))
    # random admissible configurations
    best = (-1e9, None)
    viol = 0
    n = 0
    for _ in range(int(sys.argv[2]) if len(sys.argv) > 2 else 300):
        a = rng.uniform(0.72, 2.0)
        b = rng.uniform(a, 2.0)
        m = rng.uniform(0, a / 2)
        h = rng.uniform(0, 0.54)
        k = rng.uniform(h, 1.30)
        p = rng.uniform(0, 1, 2)
        q = rng.uniform(0, 1, 2)
        sd, reduced = min_sq_dist(a, b, m, h, k, p, q)
        if sd < 0.72 or not reduced:
            continue
        # v must be a shortest vector independent of u: lattice vectors off Zu >= b
        val, _ = score2(a, b, m, h, k, p, q, RC=9.0)
        bd, _ = sg.box_bound(tiny_box(a, b, m, h, k))
        n += 1
        if bd < val:
            viol += 1
        if val > best[0]:
            best = (val, (a, b, m, h, k, tuple(p), tuple(q)), bd)
    print("random admissible:", n, "bound violations:", viol)
    print("max -2E found:", best)
