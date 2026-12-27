"""Per-realization joint distribution of (MK tau, Sen slope) for SPEI-3-like series.
Question: given Sen slope near -9.91e-5 (Zone 1 of Table 1), how often is |tau| <= 2.84e-3?
Noise models: MA(2) 3-month mean of white noise; and same plus AR(1) phi=0.3 on the monthly input.
Each series rescaled to sd 1 (sd 0.8 tested by rescaling sigma)."""
import numpy as np, sys
from multiprocessing import Pool
n = 1368
I, J = np.triu_indices(n, 1)
LAG = (J - I).astype(float)

def one(args):
    seed, model, sigma = args
    rng = np.random.default_rng(seed)
    b = rng.uniform(-2.5e-4, 0.5e-4)
    w = rng.standard_normal(n + 2 + 200)
    if model == "ar":
        for t in range(1, len(w)):
            w[t] += 0.3 * w[t - 1]
    w = w[200:]
    e = np.convolve(w, np.ones(3) / 3, "valid"); e = sigma * e / e.std()
    x = b * np.arange(n) + e
    d = x[J] - x[I]
    tau = np.sign(d).sum() / len(d)
    sen = np.median(d / LAG)
    return b, tau, sen

if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 1600
    with Pool(16) as p:
        for model, sigma in (("ma", 1.0), ("ar", 1.0), ("ma", 0.8)):
            r = np.array(p.map(one, [(20261227 + k, model, sigma) for k in range(N)], chunksize=10))
            b, tau, sen = r.T
            ratio = sen / tau
            sel = (sen < -9.91e-5 * 0.8) & (sen > -9.91e-5 * 1.2)
            print(f"model={model} sigma={sigma} N={N}")
            print(f"  corr(tau,sen)={np.corrcoef(tau, sen)[0,1]:.4f}; overall median Sen/tau={np.median(ratio):.3e}, "
                  f"1-99% of Sen/tau where |tau|>0.01: {np.percentile(ratio[abs(tau)>0.01],[1,99])}")
            print(f"  realizations with Sen in -9.91e-5 +-20%: {sel.sum()}; their tau range "
                  f"{tau[sel].min():+.4f}..{tau[sel].max():+.4f}, median {np.median(tau[sel]):+.4f}; "
                  f"count with |tau|<=0.00284: {(abs(tau[sel])<=0.00284).sum()}")
            print(f"  their Sen/tau range {ratio[sel].min():.3e}..{ratio[sel].max():.3e}")
