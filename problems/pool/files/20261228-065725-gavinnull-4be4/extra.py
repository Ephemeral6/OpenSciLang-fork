"""Extra checks using judge.py definitions: divE column norms and the x100 zero-threshold crossing."""
import random, sys
import numpy as np
import mpmath as mp
sys.argv = [sys.argv[0]]
import judge as J

# 1) |div E| column norm over 5 samples (one-term scalar theory -> 5 rows), omega = 100
rng = random.Random(2899)
norms = []
for s in range(2000):
    M = J.build(('divE',), rng, 'single', 1.0, 'comp1', True)
    norms.append(np.linalg.norm(M[:, 0]))
norms = np.array(norms)
print("divE 5-row column norm: median %.3e, min %.3e, max %.3e" % (np.median(norms), norms.min(), norms.max()))
print("fraction < 1e-30 (zeroed at scale 1): %.4f" % np.mean(norms < 1e-30))
print("fraction >= 1e-32 (x100 crosses 1e-30): %.4f" % np.mean(norms >= 1e-32))

# analytic check of div E for Eq. (6): div E = -2 K cos(theta) cos(phase) / r^2, K = mu p0 w^2/(4 pi)
X = J.sample(random.Random(7))
num = J.FS['divE'](*X, mp.mpf(100))
xx, yy, zz, tt = X
R = mp.sqrt(xx**2 + yy**2 + zz**2)
K = mp.mpf(4) * mp.pi * mp.mpf(10)**-7 * 100000 * 100**2 / (4 * mp.pi)
ana = -2 * K * (zz / R) * mp.cos(100 * (tt - R / 299792458)) / R**2
print("divE symbolic %s  analytic %s  rel diff %s" % (mp.nstr(num, 12), mp.nstr(ana, 12), mp.nstr(abs(num - ana) / abs(ana), 3)))

# 2) singleton divE at scaleE = 1 and 100, several seeds
for sc in (1.0, 100.0):
    acc = 0
    for seed in range(200):
        M = J.build(('divE',), random.Random(seed), 'single', sc, 'comp1', True)
        Mh = np.column_stack([np.ones(len(M)), M])  # helper column as in supplement code
        ok, _ = J.judge(Mh)
        acc += ok
    print("scaleE=%g: divE singleton accepted in %d/200 seeds" % (sc, acc))
# (rescale invariance: see rescale.py)
