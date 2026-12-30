#!/usr/bin/env python3
"""Float controls for lp_cert2.py (not part of the proof).
1. direct 3D lattice sum vs. layer decomposition for FCC, 9R-type, eclipsed and random members;
2. rigorous box bounds (lp_cert2.Solver2.box_lb) never exceed the direct energy of a member inside the box;
3. writes crystal.py input files for three members.
usage: control.py NRAND OUTDIR"""
import sys, json, math, os
import numpy as np
import lp_cert2 as L2

SQ3 = math.sqrt(3.0)
E1 = np.array([1.0, 0, 0]); E2 = np.array([0.5, SQ3 / 2, 0])


def cart(s):  # skew -> cartesian (2D)
    return s[0] * E1[:2] + s[1] * E2[:2]


def direct(s, h, lam, Rc=14.0):
    """per-atom energy by direct summation over |d| <= Rc (lam units) plus a mean-field tail."""
    s = [cart(v) for v in s]
    x = [np.zeros(3), np.array([*s[0], h[0]]), np.array([*(s[0] + s[1]), h[0] + h[1]])]
    c = np.array([*(s[0] + s[1] + s[2]), h[0] + h[1] + h[2]])
    R = Rc / lam
    M = int(R) + 3; K = int(R / c[2]) + 3
    i, j, k = np.meshgrid(np.arange(-M - 2 * K, M + 2 * K + 1), np.arange(-M - 2 * K, M + 2 * K + 1), np.arange(-K, K + 1), indexing='ij')
    T = i.ravel()[:, None] * E1 + j.ravel()[:, None] * E2 + k.ravel()[:, None] * c
    tot = 0.0
    for a in range(3):
        for b in range(3):
            d = T + x[b] - x[a]
            r2 = (d * d).sum(1) * lam * lam
            r2 = r2[(r2 > 1e-12) & (r2 <= Rc * Rc)]
            tot += 0.5 * (r2 ** -6 - 2 * r2 ** -3).sum()
    rho = 3 / (abs(np.linalg.det(np.array([E1, E2, c]))) * lam ** 3)
    tail = -4 * math.pi * rho * Rc ** -3 / 3   # (1/2)*rho*int_{Rc} 4 pi r^2 (-2 r^-6) dr
    return tot / 3 + tail


NL = 40
_i, _j = np.meshgrid(np.arange(-NL, NL + 1), np.arange(-NL, NL + 1), indexing='ij')
LI = _i.ravel().astype(float); LJ = _j.ravel().astype(float)
RD = 0.85 * NL        # explicit disc radius (inside the index box)


def ph(q):
    return q ** -6 - 2 * q ** -3


def layer(s, h, lam, nmax=120):
    """layer decomposition with the true offsets (float, own lattice sums, disc + mean-field rest)."""
    q0 = LI ** 2 + LI * LJ + LJ ** 2
    m = (q0 > 0) & (q0 <= RD * RD)
    tot = 0.5 * (ph(lam * lam * q0[m]).sum() - 2 * lam ** -6 * (math.pi / (SQ3 / 2)) * RD ** -4 / 2)
    for i in range(3):
        off = np.zeros(2); z = 0.0
        for n in range(1, nmax + 1):
            k = (i + n - 1) % 3
            off = off + np.array(s[k]); z += h[k]
            a, b = off[0] % 1.0, off[1] % 1.0
            x = LI + a; y = LJ + b
            if z < 6:
                q2 = x * x + x * y + y * y
                mm = q2 <= RD * RD
                q = lam * lam * (q2[mm] + z * z)
                tot += (ph(q).sum() - 2 * lam ** -6 * (math.pi / (SQ3 / 2)) * (RD * RD + z * z) ** -2 / 2) / 3
            else:
                tot += math.pi / (SQ3 / 2) * (lam ** -12 * z ** -10 / 5 - lam ** -6 * z ** -4) / 3
    return tot


def best_lam(f, s, h):
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda l: f(s, h, l), bounds=(0.9, 1.05), method='bounded', options={'xatol': 1e-9})
    return r.x, r.fun


def to_json(s, h, lam, path):
    sc = [cart(v) for v in s]
    c = np.array([*(sc[0] + sc[1] + sc[2]), h[0] + h[1] + h[2]])
    cell = np.array([E1, E2, c]) * lam
    xs = [np.zeros(3), np.array([*sc[0], h[0]]) * lam, np.array([*(sc[0] + sc[1]), h[0] + h[1]]) * lam]
    fr = [np.linalg.solve(cell.T, v) for v in xs]
    json.dump({"cell": [[repr(float(v)) for v in row] for row in cell],
               "atoms": [[repr(float(v)) for v in f] for f in fr]}, open(path, 'w'))


if __name__ == '__main__':
    nr = int(sys.argv[1]); od = sys.argv[2]
    os.makedirs(od, exist_ok=True)
    H = (1 / 3, 1 / 3); C_ = (2 / 3, 2 / 3); O = (0.0, 0.0)
    cases = {
        'FCC': ([H, H, H], [0.8164, 0.8164, 0.8164]),
        '9R': ([H, H, C_], [0.8164, 0.8164, 0.8164]),
        'AAB-eclipsed': ([H, C_, O], [0.8232, 0.8232, 0.9706]),
    }
    for name, (s, h) in cases.items():
        l1, e1 = best_lam(direct, s, h); l2, e2 = best_lam(layer, s, h)
        print(f'{name}: direct E*={e1:.9f} (lam {l1:.6f})  layer E*={e2:.9f} (lam {l2:.6f})  diff {e1 - e2:.2e}')
        to_json(s, h, l1, os.path.join(od, f'ctl_{name}.json'))
    rng = np.random.default_rng(7)
    T1 = -8.611063548223
    for cls, sig in (('out', 0.05), ('on', 0.0)):
        S = L2.Solver2(cls, sig, 0.625, T1)
        worst = math.inf
        for t in range(nr):
            while True:
                s = [rng.uniform(0, 1, 2) for _ in range(3)]
                if cls == 'on':
                    s[2] = np.zeros(2)
                hh = s[2] - 1 / 3
                d2 = hh[0] ** 2 + hh[0] * hh[1] + hh[1] ** 2
                hh2 = s[2] - 2 / 3
                d2b = hh2[0] ** 2 + hh2[0] * hh2[1] + hh2[1] ** 2
                # distance to nearest hollow (both types, all translates)
                dmin = min(min(((s[2][0] - u - a) ** 2 + (s[2][0] - u - a) * (s[2][1] - v - a) + (s[2][1] - v - a) ** 2)
                               for u in (-1, 0, 1) for v in (-1, 0, 1)) for a in (1 / 3, 2 / 3))
                if cls == 'on' or dmin >= sig * sig:
                    break
            if t < nr // 2:   # near the relaxed optimum
                s[0] = np.array([1 / 3, 1 / 3]) + rng.normal(0, 0.02, 2); s[1] = np.array([2 / 3, 2 / 3]) + rng.normal(0, 0.02, 2)
                h = list(np.array([0.817, 0.817, 0.82 if cls == 'out' else 0.97]) + rng.normal(0, 0.01, 3)); lam = 0.971 + rng.normal(0, 0.003)
            else:
                h = list(rng.uniform(0.625, 1.3, 3)); lam = rng.uniform(0.9, 1.1)
            e = direct(s, h, lam)
            w = 5e-4
            box = [lam - w / 4, lam + w / 4] + sum([[v - w / 2, v + w / 2] for v in h], [])
            box = [max(b, 0.625) if 2 <= i else b for i, b in enumerate(box)]
            lb, _ = S.box_lb(box)
            worst = min(worst, e - lb)
            if e - lb < 0:
                print('VIOLATION', cls, s, h, lam, e, lb)
        print(f'{cls} sig={sig}: {nr} random members, min(E_direct - box LB) = {worst:.3e}')
