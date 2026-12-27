"""Own direct 3D Kepler Monte Carlo for the wide-cutoff model (a=GM=1, f(e)=2e).

Each system: e=sqrt(U), mean anomaly M~U(0,2pi) (time-uniform phase), Kepler solved by
Newton, position/velocity in the orbit plane, isotropic line of sight n.  g=s/a=|r_perp|,
u=|v_perp| sqrt(s).  Per worker (= batch) we histogram g in 20000 bins of width 1e-4 with
weights g^-(1+gamma) for all, u>1 and u>1.2 (gamma=-0.5,-1,-1.5,-2), and for gamma=-0.5 a
2D histogram (g width 0.005, u width 0.001) for medians.
Usage: python mc_wb.py NWORK PER_WORKER CHUNK SEED OUT.npz
"""
import sys
import numpy as np
from multiprocessing import Pool

GAMS = (-0.5, -1.0, -1.5, -2.0)
NG = 20000


def kepler(M, e):
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(60):
        f = E - e * np.sin(E) - M
        E = E - f / (1 - e * np.cos(E))
        if np.max(np.abs(f)) < 1e-13:
            break
    res = np.max(np.abs(E - e * np.sin(E) - M))
    assert res < 1e-10, res
    return E


def sample(rng, n, time_weighted=True):
    e = np.sqrt(rng.random(n))
    if time_weighted:
        E = kepler(rng.random(n) * 2 * np.pi, e)
    else:  # negative control: eccentric anomaly uniform, no time weight
        E = rng.random(n) * 2 * np.pi
    c, s_ = np.cos(E), np.sin(E)
    q = np.sqrt(1 - e * e)
    R = 1 - e * c
    rx, ry = c - e, q * s_
    vx, vy = -s_ / R, q * c / R
    ct = rng.random(n) * 2 - 1
    st = np.sqrt(1 - ct * ct)
    ph = rng.random(n) * 2 * np.pi
    nx, ny = st * np.cos(ph), st * np.sin(ph)
    rn = rx * nx + ry * ny
    vn = vx * nx + vy * ny
    g = np.sqrt(np.maximum(rx * rx + ry * ry - rn * rn, 0))
    vp2 = np.maximum(vx * vx + vy * vy - vn * vn, 0)
    u2 = vp2 * g
    return g, u2


def work(args):
    seed, per, chunk = args
    rng = np.random.default_rng(seed)
    H = np.zeros((len(GAMS), 3, NG))
    H2 = np.zeros((400, 1415))
    cnt = np.zeros((2, NG))  # unweighted counts all / u>1 (= gamma=-1 weights)
    maxviol = -1.0
    done = 0
    while done < per:
        n = min(chunk, per - done)
        g, u2 = sample(rng, n)
        maxviol = max(maxviol, float(np.max(u2 - (2 - g))))
        ib = np.minimum((g / 1e-4).astype(np.int64), NG - 1)
        f1 = u2 > 1.0
        f2 = u2 > 1.44
        for k, gam in enumerate(GAMS):
            w = g ** (-(1 + gam))
            H[k, 0] += np.bincount(ib, w, NG)
            H[k, 1] += np.bincount(ib[f1], w[f1], NG)
            H[k, 2] += np.bincount(ib[f2], w[f2], NG)
        w = g ** (-0.5)
        iu = np.minimum((np.sqrt(u2) / 1e-3).astype(np.int64), 1414)
        ig = np.minimum((g / 0.005).astype(np.int64), 399)
        H2 += np.bincount(ig * 1415 + iu, w, 400 * 1415).reshape(400, 1415)
        done += n
    return H, H2, maxviol


def controls(seed):
    rng = np.random.default_rng(seed)
    # positive control: face-on circular orbit gives u=1 at every phase
    E = rng.random(1000) * 2 * np.pi
    r = np.stack([np.cos(E), np.sin(E)]); v = np.stack([-np.sin(E), np.cos(E)])
    u_face = np.hypot(*v) * np.sqrt(np.hypot(*r))
    # mass overestimated 4x: u scales as M^-1/2 -> 0.5
    # negative control: drop the time weight (uniform E), untruncated gamma=-1 u>1 fraction
    g, u2 = sample(rng, 4_000_000, time_weighted=False)
    g1, u21 = sample(rng, 4_000_000, time_weighted=True)
    return (float(u_face.min()), float(u_face.max()), float(np.mean(u_face) / 2),
            float(np.mean(u2 > 1)), float(np.mean(u21 > 1)))


if __name__ == "__main__":
    nw, per, chunk, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    seeds = np.random.SeedSequence(seed).spawn(nw + 1)
    with Pool(nw) as pool:
        res = pool.map(work, [(s, per, chunk) for s in seeds[:nw]])
    H = np.stack([r[0] for r in res])
    H2 = np.stack([r[1] for r in res])
    mv = max(r[2] for r in res)
    ctl = controls(seeds[nw])
    np.savez_compressed(out, H=H, H2=H2.sum(0), H2b=H2[:, :, :], maxviol=mv, ctl=np.array(ctl),
                        meta=np.array([nw, per, chunk, seed]))
    print("done maxviol", mv, "controls", ctl)
