"""Data test: does the catalog's parallax-difference distribution show the depth term that the cut truncates?

Usage: python check_dvarpi.py all_columns_catalog.fits.gz OUT.json

Sample: R_chance_align < 0.1, theta > 5 arcsec (so b = 3), ruwe1 and ruwe2 < 1.4.
Observed statistic: x = (varpi1 - varpi2)/sqrt(e1^2 + e2^2) with reported errors; fraction of pairs with |x| > 2.
Prediction for each pair: x = +-eta*zeta + F*n, n ~ N(0,1), kept if |x| < 3, where zeta = |z|/s follows the
scale-free Newtonian model (thermal e <= 0.999, gamma = -1; plxsel_model.orbits) and F is the pair's error
inflation from El-Badry et al. (2021), subsection "Fitting function to inflate sigma_varpi"
(f(G) per star, G clipped to [7, 21]):
F^2 = (f1^2 e1^2 + f2^2 e2^2)/(e1^2 + e2^2).   Null prediction: same with eta = 0 (no depth term).
"""
import json
import sys

import numpy as np
from scipy.special import ndtr

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from plxsel_model import orbits  # noqa: E402

SEED = 20261228
NZ = 400_000
ETA = np.concatenate([[0.0], np.logspace(-3, 2, 51)])
FG = np.round(np.arange(0.80, 2.001, 0.02), 4)
EBINS = [0.0, 0.1, 0.3, 1.0, 3.0, 10.0, np.inf]


def f_of_G(G):
    G = np.clip(G, 7.0, 21.0)
    return 0.21 * np.exp(-((G - 12.65) ** 2) / 0.90 ** 2) + 1.141 + 0.0040 * G - 0.00062 * G ** 2


def table(zeta, w):
    P = np.empty((len(ETA), len(FG)))
    for i, eta in enumerate(ETA):
        x = eta * zeta
        for j, F in enumerate(FG):
            k3 = ndtr((3 - x) / F) - ndtr((-3 - x) / F)
            k2 = ndtr((2 - x) / F) - ndtr((-2 - x) / F)
            P[i, j] = np.sum(w * (k3 - k2)) / np.sum(w * k3)
    return P


def lookup(P, eta, F):
    le = np.log10(ETA[1:])
    li = np.clip(np.log10(np.maximum(eta, ETA[1])), le[0], le[-1])
    # interpolate along eta for every F column, then along F
    cols = np.stack([np.interp(li, le, P[1:, j]) for j in range(len(FG))], 1)
    cols = np.where((eta < ETA[1])[:, None], P[0][None, :], cols)
    Fi = np.clip(F, FG[0], FG[-1])
    j = np.clip(np.searchsorted(FG, Fi) - 1, 0, len(FG) - 2)
    t = (Fi - FG[j]) / (FG[j + 1] - FG[j])
    r = np.arange(len(eta))
    return cols[r, j] * (1 - t) + cols[r, j + 1] * t


def main():
    rng = np.random.default_rng(SEED)
    g, u, zeta = orbits(rng, NZ, "thermal999")
    w = np.ones_like(g)  # gamma = -1 -> w = g^0
    P = table(zeta, w)

    from astropy.io import fits
    cols = ["parallax1", "parallax_error1", "parallax2", "parallax_error2", "pairdistance",
            "R_chance_align", "ruwe1", "ruwe2", "phot_g_mean_mag1", "phot_g_mean_mag2"]
    with fits.open(sys.argv[1], memmap=False) as hdul:
        D = {c: np.asarray(hdul[1].data[c], dtype=np.float64) for c in cols}
    th = 3600 * D["pairdistance"]
    e1, e2 = D["parallax_error1"], D["parallax_error2"]
    sd = np.hypot(e1, e2)
    pw = (D["parallax1"] / e1 ** 2 + D["parallax2"] / e2 ** 2) / (e1 ** -2 + e2 ** -2)
    eta = th * pw / 206265.0 / sd
    x = (D["parallax1"] - D["parallax2"]) / sd
    f1, f2 = f_of_G(D["phot_g_mean_mag1"]), f_of_G(D["phot_g_mean_mag2"])
    F = np.sqrt((f1 ** 2 * e1 ** 2 + f2 ** 2 * e2 ** 2) / sd ** 2)
    sel = (D["R_chance_align"] < 0.1) & (th > 5) & (D["ruwe1"] < 1.4) & (D["ruwe2"] < 1.4)
    sel &= np.isfinite(F) & np.isfinite(x)
    dG = np.abs(D["phot_g_mean_mag1"] - D["phot_g_mean_mag2"])
    out = {"seed": SEED, "NZ": NZ, "N_sel": int(sel.sum()), "subsets": {}}
    for name, sub in (("all", sel), ("dG<1", sel & (dG < 1))):
        es, xs, Fs = eta[sub], x[sub], F[sub]
        # common rescaling k of F, fitted so that the null prediction matches the eta < 0.1 bin
        low = es < 0.1
        obs_low = np.mean(np.abs(xs[low]) > 2)
        lo_k, hi_k = 0.7, 1.6
        for _ in range(40):
            k = 0.5 * (lo_k + hi_k)
            if lookup(P, np.zeros(low.sum()), k * Fs[low]).mean() < obs_low:
                lo_k = k
            else:
                hi_k = k
        rows = []
        for kk in (1.0, k):
            pred = lookup(P, es, kk * Fs)
            null = lookup(P, np.zeros(len(es)), kk * Fs)
            for lo, hi in zip(EBINS[:-1], EBINS[1:]):
                m = (es >= lo) & (es < hi)
                n = int(m.sum())
                if n == 0:
                    continue
                obs = float(np.mean(np.abs(xs[m]) > 2))
                row = {"k": float(kk), "eta_lo": lo, "eta_hi": None if np.isinf(hi) else hi, "N": n,
                       "obs_frac_|x|>2": obs, "obs_se": float(np.sqrt(obs * (1 - obs) / n)),
                       "pred_depth": float(pred[m].mean()), "pred_null": float(null[m].mean()),
                       "F_median": float(np.median(Fs[m])), "eta_median": float(np.median(es[m]))}
                rows.append(row)
                print(name, json.dumps(row), flush=True)
        out["subsets"][name] = {"N": int(sub.sum()), "k_fit": float(k), "rows": rows}
    with open(sys.argv[2], "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
