"""Plain Monte Carlo cross-check of proj.py (indicator, no analytic step).
Samples e, mean anomaly M, solves Kepler, random isotropic line of sight.
usage: python -I brute.py MODE NCHUNK   MODE in thermal999 | circular | trueanom
"""
import sys
import numpy as np

mode, nchunk = sys.argv[1], int(sys.argv[2])
rng = np.random.default_rng(20261228)
K = 1 << 22
cnt12 = cnt_s2 = 0
hist = np.zeros(4000, dtype=np.int64)          # u bins of width 0.0005 on [0, 2)
N = 0
for _ in range(nchunk):
    if mode == "circular":
        e = np.zeros(K)
    else:
        e = 0.999 * np.sqrt(rng.random(K))
    M = 2 * np.pi * rng.random(K)
    if mode == "trueanom":                     # wrong-model negative control
        nu = M
        r = (1 - e * e) / (1 + e * np.cos(nu))
        E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    else:
        E = M + 0.85 * e * np.sign(np.sin(M))   # Danby starting value
        for _ in range(60):
            E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        assert np.max(np.abs(E - e * np.sin(E) - M)) < 1e-12
    q = np.sqrt(1 - e * e)
    pos = np.stack([np.cos(E) - e, q * np.sin(E), np.zeros(K)], 1)
    r = 1 - e * np.cos(E)
    vel = np.stack([-np.sin(E) / r, q * np.cos(E) / r, np.zeros(K)], 1)
    z = 2 * rng.random(K) - 1
    ph = 2 * np.pi * rng.random(K)
    n = np.stack([np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z], 1)
    rn = np.sum(pos * n, 1)
    vn = np.sum(vel * n, 1)
    s = np.sqrt(np.sum(pos * pos, 1) - rn * rn)
    vp2 = np.sum(vel * vel, 1) - vn * vn
    u = np.sqrt(vp2 * s)
    cnt12 += int(np.sum(u > 1.2))
    cnt_s2 += int(np.sum(u > np.sqrt(2)))
    hist += np.bincount(np.minimum((u / 0.0005).astype(np.int64), 3999), minlength=4000)
    N += K
p = cnt12 / N
c = np.cumsum(hist)
med_bin = np.searchsorted(c, N / 2)
print(f"mode={mode} N={N} P(u>1.2)={p:.6e} +- {np.sqrt(p*(1-p)/N):.1e}"
      f" n(u>sqrt2)={cnt_s2} median in [{med_bin*0.0005:.4f},{(med_bin+1)*0.0005:.4f})")
