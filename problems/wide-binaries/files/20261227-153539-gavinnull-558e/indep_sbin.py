"""Independent re-computation: u = v_perp / sqrt(GM/s) at fixed projected separation s
for a power-law semimajor-axis population dN/da ~ a^gamma (noise-free two-body orbits).

Part 1: weighted single-system prediction (weight g^-(1+gamma), g = s/a) vs direct
        log10 s binning of a population with log10 a ~ U(1,7) reweighted by a^(gamma+1).
Part 2: eccentricity index alpha(log10 a) = 1.25 tanh((w-1.87)/0.88) + 0.12 (0 for w<1.78),
        log10 a ~ U(0.5,7), merged log10 s bins [2,3) and [3.5,4.5).
Usage: python indep_sbin.py [batch_size] [n_proc]   (seed fixed below)
"""
import sys
import numpy as np
from multiprocessing import Pool

SEED = 985897
BATCH = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 12
NB1, NB2 = 16, 64
GAMMAS = (-0.5, -1.0, -1.5, -2.0)
QS = (0.16, 0.5, 0.84, 0.95)
BINS1 = ((2.5, 3.0), (3.5, 4.0), (4.5, 5.0), (6.5, 7.0))
BINS2 = ((2.0, 3.0), (3.5, 4.5))
EMAX = 0.999


def alpha_hwang(w):
    al = 1.25 * np.tanh((w - 1.87) / 0.88) + 0.12
    return np.where(w < 1.78, 0.0, al)


def draw_e(rng, n, model, loga=None):
    U = rng.random(n)
    if model == "circ":
        return np.zeros(n)
    if model == "thermal":           # f(e) ~ e on [0, 0.999]
        return EMAX * np.sqrt(U)
    if model == "a132":              # f(e) ~ e^1.32 on [0, 0.999]
        return EMAX * U ** (1 / 2.32)
    if model == "hwang":
        return EMAX * U ** (1 / (1 + alpha_hwang(loga)))
    raise ValueError(model)


def solve_kepler(M, e):
    lo = np.full_like(M, -np.pi)
    hi = np.full_like(M, np.pi)
    for _ in range(60):              # bisection, f(E)=E-e sinE-M is increasing
        mid = 0.5 * (lo + hi)
        f = mid - e * np.sin(mid) - M
        lo = np.where(f < 0, mid, lo)
        hi = np.where(f < 0, hi, mid)
    E = 0.5 * (lo + hi)
    for _ in range(2):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    res = np.abs(E - e * np.sin(E) - M).max()
    assert res < 1e-10, res
    return E


def gU(rng, e):
    """Return g = s/a and U = v_perp / sqrt(GM/s) for unit a, GM."""
    n = e.size
    M = rng.uniform(-np.pi, np.pi, n)        # uniform in time
    E = solve_kepler(M, e)
    cE, sE = np.cos(E), np.sin(E)
    b = np.sqrt(1 - e * e)
    x, y = cE - e, b * sE
    den = 1 - e * cE
    vx, vy = -sE / den, b * cE / den
    c = rng.uniform(-1, 1, n)                # isotropic line of sight in orbital frame
    ph = rng.uniform(0, 2 * np.pi, n)
    st = np.sqrt(1 - c * c)
    nx, ny = st * np.cos(ph), st * np.sin(ph)
    rn = x * nx + y * ny
    vn = vx * nx + vy * ny
    s2 = np.maximum(x * x + y * y - rn * rn, 0)
    v2 = np.maximum(vx * vx + vy * vy - vn * vn, 0)
    g = np.sqrt(s2)
    return g, np.sqrt(v2) * np.sqrt(g)


def wstats(u, w):
    o = np.argsort(u)
    us, ws = u[o], w[o]
    cw = np.cumsum(ws)
    tot = cw[-1]
    qs = [us[min(np.searchsorted(cw, q * tot), us.size - 1)] for q in QS]
    return np.array(qs + [ws[us > 1].sum() / tot, ws[us > 1.2].sum() / tot, tot])


def task1(args):
    model, kind, b = args
    rng = np.random.default_rng(np.random.SeedSequence([SEED, 1, ["circ", "thermal", "a132"].index(model), int(kind == "direct"), b]))
    e = draw_e(rng, BATCH, model)
    g, u = gU(rng, e)
    out = {"umax": u.max()}
    if kind == "pred":
        for gm in GAMMAS:
            out[gm] = wstats(u, g ** (-(1 + gm)))
        if model == "circ":                  # extras for the circular gamma=-2, s/a2=0.5 example
            w = g
            out["eps"] = (w * (g < 0.5)).sum() / w.sum()
            h_all, _ = np.histogram(u, bins=400, range=(0, 1), weights=w)
            h_cut, _ = np.histogram(u[g >= 0.5], bins=400, range=(0, 1), weights=w[g >= 0.5])
            out["h"] = (h_all, h_cut)
    else:
        loga = rng.uniform(1, 7, BATCH)
        logs = loga + np.log10(np.maximum(g, 1e-300))
        a = 10 ** loga
        for gm in GAMMAS:
            w = a ** (gm + 1)
            for lo, hi in BINS1:
                m = (logs >= lo) & (logs < hi)
                out[(gm, lo)] = wstats(u[m], w[m])
    return model, kind, b, out


def task2(b):
    rng = np.random.default_rng(np.random.SeedSequence([SEED, 2, b]))
    loga = rng.uniform(0.5, 7, BATCH)
    e = draw_e(rng, BATCH, "hwang", loga)
    g, u = gU(rng, e)
    logs = loga + np.log10(np.maximum(g, 1e-300))
    a = 10 ** loga
    out = {}
    for gm in (-1.0, -1.5):
        w = a ** (gm + 1)
        for lo, hi in BINS2:
            m = (logs >= lo) & (logs < hi)
            uu, ww = u[m], w[m]
            out[(gm, lo)] = (wstats(uu, ww)[1], ww[uu > 1].sum(), ww[uu > 1.2].sum(), ww.sum())
    return b, out


def mse(arr):
    arr = np.asarray(arr)
    return arr.mean(0), arr.std(0, ddof=1) / np.sqrt(len(arr))


if __name__ == "__main__":
    print(f"seed {SEED}, batch {BATCH}, part1 batches {NB1}, part2 batches {NB2}, numpy {np.__version__}")
    jobs = [(m, k, b) for m in ("circ", "thermal", "a132") for k in ("pred", "direct") for b in range(NB1)]
    with Pool(NPROC) as p:
        r1 = p.map(task1, jobs)
        r2 = p.map(task2, range(NB2))
    umax = max(o["umax"] for *_, o in r1)
    print(f"Part 1: max u over all samples = {umax:.6f} (sqrt2 = {np.sqrt(2):.6f})")
    names = ["q16", "q50", "q84", "q95", "f>1", "f>1.2"]
    for model in ("circ", "thermal", "a132"):
        P = [o for m, k, b, o in r1 if m == model and k == "pred"]
        D = [o for m, k, b, o in r1 if m == model and k == "direct"]
        for gm in GAMMAS:
            pm, ps = mse([o[gm][:6] for o in P])
            print(f"\n[{model} gamma={gm}] predicted: " + " ".join(f"{n}={v:.5f}+-{s:.5f}" for n, v, s in zip(names, pm, ps)))
            for lo, hi in BINS1:
                dm, ds = mse([o[(gm, lo)][:6] for o in D])
                z = (dm - pm) / np.sqrt(ps ** 2 + ds ** 2)
                print(f"  bin [{lo},{hi}) direct: " + " ".join(f"{n}={v:.5f}" for n, v in zip(names, dm))
                      + f" | diff q50={dm[1]-pm[1]:+.5f} f>1.2 diff={dm[5]-pm[5]:+.5f} max|z|={np.nanmax(np.abs(z)):.2f}")
            if model == "circ":
                w1 = sum(o[(gm, 2.5)][6] for o in D)
                w2 = sum(o[(gm, 3.5)][6] for o in D)
                rb = [o[(gm, 3.5)][6] / o[(gm, 2.5)][6] for o in D]
                print(f"  count ratio [3.5,4)/[2.5,3) = {w2/w1:.4f} +- {np.std(rb, ddof=1)/np.sqrt(len(rb)):.4f} (10^(g+1) = {10**(gm+1):.4f})")
    P = [o for m, k, b, o in r1 if m == "circ" and k == "pred"]
    eps = np.mean([o["eps"] for o in P])
    ha = sum(o["h"][0] for o in P)
    hc = sum(o["h"][1] for o in P)
    tv = 0.5 * np.abs(ha / ha.sum() - hc / hc.sum()).sum()
    print(f"\ncircular gamma=-2, s/a2=0.5: eps MC = {eps:.5f}, exact 1/3-sqrt3/(2pi) = {1/3-np.sqrt(3)/(2*np.pi):.5f}; "
          f"u TV (400 bins on [0,1)) = {tv:.4f}")
    print("\nPart 2 (Hwang alpha(log10 a) injection):")
    for gm in (-1.0, -1.5):
        med_in = [o[(gm, 2.0)][0] for b, o in r2]
        med_out = [o[(gm, 3.5)][0] for b, o in r2]
        mi, si = mse(med_in)
        mo, so = mse(med_out)
        rat, rs = mse(np.array(med_out) / np.array(med_in))
        print(f" gamma={gm}: median [2,3) = {mi:.5f}+-{si:.5f}, [3.5,4.5) = {mo:.5f}+-{so:.5f}, ratio = {rat:.4f}+-{rs:.4f}")
        for j, lab in ((1, "u>1"), (2, "u>1.2")):
            fin = np.array([o[(gm, 2.0)][j] / o[(gm, 2.0)][3] for b, o in r2])
            fout = np.array([o[(gm, 3.5)][j] / o[(gm, 3.5)][3] for b, o in r2])
            Fin = sum(o[(gm, 2.0)][j] for b, o in r2) / sum(o[(gm, 2.0)][3] for b, o in r2)
            Fout = sum(o[(gm, 3.5)][j] for b, o in r2) / sum(o[(gm, 3.5)][3] for b, o in r2)
            # delete-one-batch jackknife for the pooled ratio
            ni = np.array([[o[(gm, 2.0)][j], o[(gm, 2.0)][3], o[(gm, 3.5)][j], o[(gm, 3.5)][3]] for b, o in r2])
            T = ni.sum(0)
            jk = np.array([((T[2]-x[2])/(T[3]-x[3])) / ((T[0]-x[0])/(T[1]-x[1])) for x in ni])
            jse = np.sqrt((len(jk) - 1) * np.var(jk))
            print(f"   {lab}: [2,3) = {Fin:.6f}, [3.5,4.5) = {Fout:.6f}, out/in = {Fout/Fin:.4f}+-{jse:.4f}")
