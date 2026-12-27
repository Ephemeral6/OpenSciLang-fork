"""Own Kepler Monte Carlo for the projection-only u distribution at fixed s (p(a) ~ 1/a limit).

With p(a) ~ 1/a the conditional distribution of geometry at fixed s carries no extra weight,
so u = v_perp / sqrt(GM/s) can be sampled from unweighted random orbits (a = 1, GM = 1).
Usage: python mc.py OUTJSON NTOTAL MODE   (MODE: thermal | tail | circular | trueanom)
"""
import sys, json, math
import numpy as np

THR = None  # filled below


def kepler(Mn, e):
    E = np.where(e > 0.8, np.pi * np.ones_like(Mn), Mn + e * np.sin(Mn))
    for _ in range(50):
        E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    return E, np.max(np.abs(E - e * np.sin(E) - Mn))


def chunk(rng, n, mode, e0=0.999):
    if mode == 'thermal':
        e = np.sqrt(rng.random(n))
    elif mode == 'tail':  # e in [e0,1) with density ~ e
        e = np.sqrt(e0 * e0 + (1 - e0 * e0) * rng.random(n))
    elif mode in ('circular',):
        e = np.zeros(n)
    elif mode == 'trueanom':
        e = np.sqrt(rng.random(n))
    if mode == 'trueanom':  # injected error: uniform true anomaly
        f = rng.random(n) * 2 * np.pi
        p = 1 - e * e
        r = p / (1 + e * np.cos(f))
        x, y = r * np.cos(f), r * np.sin(f)
        h = np.sqrt(p)
        vx, vy = -np.sin(f) / h, (e + np.cos(f)) / h
        res = 0.0
    else:
        Mn = rng.random(n) * 2 * np.pi
        E, res = kepler(Mn, e)
        b = np.sqrt(1 - e * e)
        x, y = np.cos(E) - e, b * np.sin(E)
        fac = 1 / (1 - e * np.cos(E))
        vx, vy = -fac * np.sin(E), fac * b * np.cos(E)
    # isotropic line of sight in the orbital frame
    cz = 2 * rng.random(n) - 1
    ph = rng.random(n) * 2 * np.pi
    sz = np.sqrt(1 - cz * cz)
    nx, ny, nz = sz * np.cos(ph), sz * np.sin(ph), cz
    r2 = x * x + y * y
    rn = x * nx + y * ny
    v2 = vx * vx + vy * vy
    vn = vx * nx + vy * ny
    s = np.sqrt(np.maximum(r2 - rn * rn, 0))
    vp2 = np.maximum(v2 - vn * vn, 0)
    u = np.sqrt(vp2 * s)
    return u, e, res


def main():
    out, ntot, mode = sys.argv[1], int(float(sys.argv[2])), sys.argv[3]
    thr = [float(t) for t in sys.argv[4].split(',')]
    seed = {'thermal': 1227001, 'tail': 1227002, 'circular': 1227003, 'trueanom': 1227004}[mode]
    rng = np.random.default_rng(seed)
    cs = 4_000_000
    cnt_all = np.zeros(len(thr), np.int64); cnt_tr = np.zeros(len(thr), np.int64)
    n_all = 0; n_tr = 0; maxres = 0.0; umax = 0.0; above_sqrt2 = 0
    hist_edges = np.linspace(0, 1.5, 1501)
    hist = np.zeros(1500, np.int64)
    done = 0
    while done < ntot:
        c = min(cs, ntot - done)
        u, e, res = chunk(rng, c, mode)
        maxres = max(maxres, float(res)); umax = max(umax, float(u.max()))
        above_sqrt2 += int((u > math.sqrt(2)).sum())
        tr = e <= 0.999
        for j, t in enumerate(thr):
            cnt_all[j] += int((u > t).sum()); cnt_tr[j] += int((u[tr] > t).sum())
        n_all += c; n_tr += int(tr.sum())
        if mode != 'tail':
            hist += np.histogram(u[tr], hist_edges)[0]
        done += c
    res = dict(mode=mode, seed=seed, n_all=n_all, n_trunc=n_tr, thresholds=thr,
               count_all=cnt_all.tolist(), count_trunc=cnt_tr.tolist(), kepler_maxres=maxres,
               umax=umax, above_sqrt2=above_sqrt2)
    if mode != 'tail':
        cdf = np.cumsum(hist) / n_tr
        i = int(np.searchsorted(cdf, 0.5))
        res['median_bin'] = [hist_edges[i], hist_edges[i + 1]]
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res))


if __name__ == '__main__':
    main()
