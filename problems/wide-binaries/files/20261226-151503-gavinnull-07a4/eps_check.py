# Removed-weight fraction eps(x) = Pr(g < x) under weight g^(-1-gamma), from explicit
# 3D Kepler orbits (sampler of mc.py), e density ~ e^alpha on [0, 0.999];
# circular orbits from the closed form eps = I_{x^2}((1-gamma)/2, 1/2).
# Usage: python eps_check.py SEED
import sys, json, math
import numpy as np
from scipy.special import betainc
import mc_sampler as ms

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 11)
xs = (0.01, 0.1, 0.5)
out = []
for gam in (-0.5, -2.0):
    for x in xs:
        out.append(dict(model='circle', gamma=gam, x=x, eps=betainc((1 - gam) / 2, 0.5, x * x)))
for alpha in (0.0, 1.0, 1.32):
    NB = 10
    acc = {(gam, x): [] for gam in (-0.5, -2.0) for x in xs}
    for b in range(NB):
        e = 0.999 * rng.uniform(0, 1, 4_000_000) ** (1 / (1 + alpha))
        g, _ = ms.orbit_sample(rng, e)
        for gam in (-0.5, -2.0):
            w = g ** (-1 - gam)
            for x in xs:
                acc[(gam, x)].append((np.sum(w * (g < x)), np.sum(w)))
    for (gam, x), rows in acc.items():
        a = np.array(rows); t = a.sum(0)
        jk = np.array([(t[0] - r[0]) / (t[1] - r[1]) for r in a])   # jackknife over batches
        se = math.sqrt((NB - 1) / NB * np.sum((jk - jk.mean()) ** 2))
        out.append(dict(model=alpha, gamma=gam, x=x, eps=t[0] / t[1], se=se))
for r in out:
    print(json.dumps(r))
