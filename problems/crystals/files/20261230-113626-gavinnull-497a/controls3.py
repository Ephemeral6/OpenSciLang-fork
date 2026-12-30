#!/usr/bin/env python3
"""Float controls for compact3.py (not part of the proof).
1. random rows: direct row sum <= row table P;
2. random 3-atom crystals (rescaled so that the minimum squared distance is
   in [0.74, 1.0]) that fall in the wide class (b >= B0): max_i W_i <= wide
   bound of their a-box; in the tall class (b < B0, a gap >= H1): average W <=
   tall bound of their (a, b, m) box.
Usage: python3 controls3.py B0 H1 ncrystals seed
"""
import sys, math
import numpy as np
import compact3 as C
import search3 as S


def rows(rng, n):
    worst = math.inf
    for _ in range(n):
        alo = 0.734375 + rng.integers(0, 160) / 128
        a = rng.uniform(alo, alo + 1 / 128)
        P = C.build_P(alo, alo + 1 / 128)
        for _ in range(20):
            rho2 = rng.uniform(0, 6)
            x = rng.uniform(0, 1)
            i = np.arange(-400, 401)
            s = rho2 + a * (i + x) ** 2
            if s.min() <= 0.735:
                continue
            direct = (2 / s ** 3 - 1 / s ** 6).sum()
            worst = min(worst, float(C.look(P, np.array([rho2]))[0]) - direct)
    return worst


def boxof(v, step, base=0.734375):
    k = math.floor((v - base) / step)
    return base + k * step, base + (k + 1) * step


def main():
    B0, H1, n, seed = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = np.random.default_rng(seed)
    print("random rows: min(P - direct) =", rows(rng, 30))
    nw = nt = 0
    slack_w = slack_t = math.inf
    maxW_w = maxW_t = -math.inf
    tries = 0
    while (nw < n or nt < n) and tries < 200 * n:
        tries += 1
        B = np.diag(rng.uniform(0.8, 2.2, 3)) + np.triu(rng.uniform(-0.6, 0.6, (3, 3)), 1)
        B = B.T
        ts = [np.zeros(3), rng.uniform(0, 1, 3) @ B, rng.uniform(0, 1, 3) @ B]
        v = S.lattice_points(B, 6.0)
        mins = math.inf
        for i in range(3):
            for j in range(3):
                d = v + ts[j] - ts[i]
                s = (d * d).sum(1)
                s = s[s > 1e-12]
                mins = min(mins, s.min())
        lam = math.sqrt(rng.uniform(0.74, 1.0) / mins)
        B = B * lam
        ts = [t * lam for t in ts]
        Wv, rho = S.energy_W(B, ts)
        if Wv is None:
            continue
        a, b, gaps = S.geometry(B, ts)
        if a < 0.735 or a > 2.9:
            continue
        if b >= B0 and nw < n:
            alo, ahi = boxof(a, 1 / 128) if a < 2 else boxof(a, 1 / 32, 2.0)
            bound = C.wide_box(alo, ahi, B0)[0]
            nw += 1
            slack_w = min(slack_w, bound - Wv.max()); maxW_w = max(maxW_w, Wv.max())
        elif b < B0 and gaps.max() >= H1 and nt < n:
            # m = |u.v| for the two shortest independent vectors
            vv = S.lattice_points(B, 4.0)
            n2 = (vv * vv).sum(1); o = np.argsort(n2); vv, n2 = vv[o][1:], n2[o][1:]
            u = vv[0]
            for k in range(1, len(vv)):
                if np.linalg.norm(np.cross(u, vv[k])) > 1e-9 * n2[k]:
                    break
            m = abs(u @ vv[k])
            alo, ahi = boxof(a, 1 / 64)
            blo, bhi = boxof(b, 1 / 32)
            blo, bhi = max(blo, alo), min(bhi, B0)
            q = min(3, int(m / (ahi / 8)))
            raw = C.build_P_raw(alo, ahi)
            bound = C.tall_box(alo, ahi, blo, bhi, q * ahi / 8, (q + 1) * ahi / 8, H1,
                               C.suffix_max(raw), C.RangeMax(raw))[0]
            nt += 1
            slack_t = min(slack_t, bound - Wv.mean()); maxW_t = max(maxW_t, Wv.mean())
    print(f"wide class: {nw} crystals, max W {maxW_w:.4f}, min(bound - W) {slack_w:.4f}")
    print(f"tall class: {nt} crystals, max W {maxW_t:.4f}, min(bound - W) {slack_t:.4f}")


if __name__ == '__main__':
    main()
