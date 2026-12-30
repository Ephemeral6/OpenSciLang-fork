"""Numerics: random scan of the K=1 LP-penalised decoupled bound over the S3 lattice range."""
import numpy as np, sys, time
from plp import bound

seed, n = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(seed)
for i in range(n):
    while True:
        a = 0.735 + rng.random() * 1.265; b = a + rng.random() * (2 - a); m = rng.random() * a / 2
        s1, s2 = rng.random(), rng.random(); H = 0.3 + rng.random() * 3.75
        L = [a, b, m, s1, s2, H]
        ux = a ** .5; vx = m / ux; vy = (b - m * m / a) ** .5
        sc = min((k * (s1 * ux + s2 * vx) + i * ux + j * vx) ** 2 + (k * s2 * vy + j * vy) ** 2 + (k * H) ** 2 for k in (1, 2) for i in range(-4, 5) for j in range(-4, 5))
        if sc < b:
            continue
        t0 = time.time()
        r = bound(L, 1, iters=25)
        if r is not None:
            break
    print('%.5f %.5f %.5f %.5f %.5f %.5f B= %.5f S= %.4f c= %s  (%.0fs)' % (*L, r[0], r[1], np.round(r[4], 3).tolist(), time.time() - t0), flush=True)
