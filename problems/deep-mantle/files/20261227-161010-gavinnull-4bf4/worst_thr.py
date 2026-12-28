"""Worst-case cumulative regional mean when the LLVP threshold is chosen independently at every
fine height slice in [-0.80, -0.50] % (no velocity scaling, no interface shifts).
For each region, find max (Africa) / min (Pacific) of the mean over h in [0, L] via Dinkelbach,
then scan L for the latest height at which max_Africa < 0 still fails / earliest where min_Pacific < 0.
usage: worst_thr.py tx2011.nc
"""
import sys
import numpy as np
import netCDF4

ROWS = {"F10V1": (1.0, 0.0), "F10V2": (0.8, 0.2)}
R_LLM, R_ULM = 0.10, 0.40
RCMB, RE, ZCMB = 3480.0, 6371.0, 2891.0
TLO, THI = -0.80, -0.50


def prem_rho(r):
    x = r / RE
    return 7.9565 - 6.4761 * x + 5.5283 * x**2 - 3.0807 * x**3


d = netCDF4.Dataset(sys.argv[1])
dep = np.array(d["depth"][:], float)
lat = np.array(d["latitude"][:], float)
lon = np.array(d["longitude"][:], float)
dvs = np.ma.filled(d["dvs"][:], np.nan).astype(float)
A = (np.cos(np.radians(lat))[:, None] * np.ones((1, lon.size))).ravel()
AFR = (((lon >= -80) & (lon < 100))[None, :] * np.ones((lat.size, 1), bool)).ravel()
dh = 1.0
hs = np.arange(dh / 2, 900, dh)


def vfield(h, mode):
    z = ZCMB - h
    if mode == "nearest":
        return dvs[np.argmin(np.abs(dep - z))].ravel()
    k = min(max(np.searchsorted(dep, z), 1), dep.size - 1)
    t = min(max((z - dep[k - 1]) / (dep[k] - dep[k - 1]), 0.0), 1.0)
    return ((1 - t) * dvs[k - 1] + t * dvs[k]).ravel()


def options(mode, cl, cu):
    """per slice: arrays (n_afr, w_afr, n_pac, w_pac) over all distinct masks with threshold in [TLO, THI]."""
    opts = []
    for h in hs:
        v = vfield(h, mode)
        R, C = (R_LLM, cl) if h < 191 else (R_ULM, cu)
        o = np.argsort(v)
        vs, a, af = v[o], A[o], AFR[o]
        vbar = (v * A).sum() / A.sum()
        # mask = first j cells in sorted order; candidate j: count of v < t for t in [TLO, THI]
        j0 = np.searchsorted(vs, TLO, side="left")
        j1 = np.searchsorted(vs, THI, side="left")
        js = np.arange(j0, j1 + 1)
        # only split points realisable by a threshold (do not split groups of tied values)
        ok = (js == 0) | (js == vs.size) | (vs[np.minimum(js, vs.size - 1)] != vs[np.maximum(js - 1, 0)])
        js = js[ok]
        ca = np.concatenate([[0], np.cumsum(a)])
        Ibar = ca[js] / A.sum()
        wr = prem_rho(RCMB + h) * (RCMB + h) ** 2 * dh
        res = []
        for sec in (af, ~af):
            asec = a * sec
            cw = np.concatenate([[0], np.cumsum(asec)])
            cv = np.concatenate([[0], np.cumsum(asec * (vs - vbar))])
            n = wr * (R * cv[js] + C * (1 - Ibar) * cw[js])
            w = wr * cw[js]
            res += [n, w]
        opts.append(res)
    return opts


def extreme(opts, L, which, sign):
    """sign=+1 maximise, -1 minimise mean over slices with h < L. which: 0 Africa, 1 Pacific."""
    sl = [o for h, o in zip(hs, opts) if h < L]
    lam = 0.0
    for _ in range(100):
        N = W = 0.0
        for o in sl:
            n, w = o[2 * which], o[2 * which + 1]
            k = np.argmax(sign * (n - lam * w))
            N += n[k]; W += w[k]
        new = N / W
        if abs(new - lam) < 1e-12:
            break
        lam = new
    return lam


for mode in ("nearest", "linear"):
    for name, (cl, cu) in ROWS.items():
        opts = options(mode, cl, cu)
        a480 = extreme(opts, 480, 0, +1)
        p480 = extreme(opts, 480, 1, -1)
        # latest L where worst-case Africa (max) still >= 0 ; earliest L where worst-case Pacific (min) < 0
        Ls = np.arange(380, 640, 1.0)
        amax = np.array([extreme(opts, L, 0, +1) for L in Ls])
        pmin = np.array([extreme(opts, L, 1, -1) for L in Ls])
        a_last = Ls[np.where(amax >= 0)[0].max()] if (amax >= 0).any() else None
        p_first = Ls[np.where(pmin < 0)[0].min()] if (pmin < 0).any() else None
        print(f"{mode:7s} {name}: L=480 worst Africa max {a480:+.4f}, worst Pacific min {p480:+.4f}; "
              f"Africa worst-case still >=0 up to L={a_last}; Pacific worst-case <0 from L={p_first}")
