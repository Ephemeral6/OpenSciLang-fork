"""Independent re-weighting Monte Carlo for the outer-cut-off statistics of 02e1 / e267.

Units GM = a = 1, so g = s/a = s and u = v_perp * sqrt(s).  Orbit: e by inverse CDF of e^alpha on [0,0.999],
mean anomaly uniform, Kepler by Newton.  Orientation: instead of rotating the orbit, draw an isotropic
line-of-sight unit vector n in the orbital frame; s^2 = r^2 - (r.n)^2, v_perp^2 = v^2 - (v.n)^2.
Weights: scale-free g^beta; sharp g^beta*1{g>=x}; exponential g^beta*exp(-x/g).
Errors: jackknife over NB batches.
Usage: python u_mc2.py SEED NPERBATCH NB ALPHA out.txt
"""
import sys
import numpy as np

EMAX = 0.999
XS = [0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.55, 0.56, 0.6]
GAMMAS = [-1.0, -1.5]


def sample(rng, n, alpha):
    e = EMAX * rng.random(n) ** (1.0 / (1.0 + alpha)) if alpha is not None else np.zeros(n)
    M = rng.uniform(-np.pi, np.pi, n)
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(60):
        f = E - e * np.sin(E) - M
        E -= f / (1 - e * np.cos(E))
    res = np.abs(E - e * np.sin(E) - M).max()
    c = np.sqrt(1 - e * e)
    X, Y = np.cos(E) - e, c * np.sin(E)
    den = 1 - e * np.cos(E)
    VX, VY = -np.sin(E) / den, c * np.cos(E) / den
    nz = rng.uniform(-1, 1, n)
    ph = rng.uniform(0, 2 * np.pi, n)
    sz = np.sqrt(1 - nz * nz)
    nx, ny = sz * np.cos(ph), sz * np.sin(ph)
    rn, vn = X * nx + Y * ny, VX * nx + VY * ny
    s2 = np.maximum(X * X + Y * Y - rn * rn, 0.0)
    vp2 = np.maximum(VX * VX + VY * VY - vn * vn, 0.0)
    s = np.sqrt(s2)
    u = np.sqrt(vp2 * s)
    r = np.sqrt(X * X + Y * Y)
    return s, u, res, vp2, r


def wmedian(u_sorted, w_sorted):
    c = np.cumsum(w_sorted)
    return u_sorted[np.searchsorted(c, 0.5 * c[-1])]


def main(seed, nper, nb, alpha, out):
    rng = np.random.default_rng(seed)
    S, U, B = [], [], []
    maxres, maxp2, viol11 = 0.0, -np.inf, 0
    for b in range(nb):
        s, u, res, vp2, r = sample(rng, nper, alpha)
        maxres = max(maxres, res)
        maxp2 = max(maxp2, float((u * u + s - 2).max()))  # Prop 2 with a=1
        viol11 += int(((1.21 * vp2 * s) > 2 - s).sum())      # negative control: v scaled by 1.1
        S.append(s.astype(np.float64)); U.append(u); B.append(np.full(nper, b, np.int32))
    s = np.concatenate(S); u = np.concatenate(U); bb = np.concatenate(B)
    del S, U, B
    o = np.argsort(u)
    s, u, bb = s[o], u[o], bb[o]
    lines = [f"seed={seed} N={nper*nb} batches={nb} alpha={alpha} kepler_maxres={maxres:.2e} "
             f"max(u^2+s/a-2)={maxp2:.3e} viol_v*1.1={viol11}"]
    hi = u > 1.2
    for gam in GAMMAS:
        beta = -(1 + gam)
        w0 = s ** beta
        def stats(w):
            tot = np.bincount(bb, w, nb); th = np.bincount(bb, w * hi, nb)
            return tot, th
        t0, h0 = stats(w0)
        F0 = h0.sum() / t0.sum()
        jk0 = (h0.sum() - h0) / (t0.sum() - t0)
        se0 = np.sqrt((nb - 1) / nb * ((jk0 - jk0.mean()) ** 2).sum())
        m0 = wmedian(u, w0)
        lines.append(f"gamma={gam} baseline median={m0:.5f} frac(u>1.2)={F0:.6f} +- {se0:.6f}")
        for kind in ("sharp", "exp"):
            for x in XS:
                w = w0 * (s >= x) if kind == "sharp" else w0 * np.exp(-x / s)
                t1, h1 = stats(w)
                F1 = h1.sum() / t1.sum()
                jk1 = (h1.sum() - h1) / (t1.sum() - t1)
                rel = F1 / F0 - 1
                jkr = jk1 / jk0 - 1
                se = np.sqrt((nb - 1) / nb * ((jkr - jkr.mean()) ** 2).sum())
                # sample-wise theta total variation, and 1 - Z (equal for sharp, an upper bound for exp)
                tv = 0.5 * np.abs(w / w.sum() - w0 / w0.sum()).sum()
                omz = 1 - t1.sum() / t0.sum()
                m1 = wmedian(u, w)
                lines.append(f"  {kind:5s} x={x:<5} dmedian={m1-m0:+.4f} frac={F1:.6f} rel={100*rel:+.2f}% "
                             f"+- {100*se:.2f}%  TVtheta={tv:.6f} 1-Z={omz:.6f}")
    txt = "\n".join(lines)
    print(txt)
    open(out, "w").write(txt + "\n")


if __name__ == "__main__":
    a = sys.argv
    alpha = None if a[4] == "circ" else float(a[4])
    main(int(a[1]), int(a[2]), int(a[3]), alpha, a[5])
