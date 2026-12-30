"""M_B on both sides of the boundary H^2 = b (a = b, m = 0, h = 0.54), and M*, M_B at G_p.
Numerics only (float64), uses msup.py from this directory.  Usage: python jump_check.py"""
import numpy as np
import msup

a = 1.2038292
for d in (-1e-9, 0.0, 1e-9):
    H = np.sqrt(a + d)
    Ms, MB = msup.evaluate([a, a, 0.0, 0.54, H - 0.54])
    print('a=b=%.7f  H^2-b=%+.0e  h\'=%.9f  index floor(128H^2/b)=%d  MB=%.7f'
          % (a, d, H - 0.54, int(np.floor(128 * H * H / a)), MB))
G = [1.20383, 1.20383, 0.0, 0.54, 0.5571925]
Ms, MB = msup.evaluate(G)
print('G_p=%s  H^2-b=%.3e  Mstar=%.7f  MB=%.7f' % (G, (G[3] + G[4]) ** 2 - G[1], Ms, MB))
