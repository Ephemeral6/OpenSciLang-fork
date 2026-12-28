"""Rescale invariance of the normalised SV ratio, separating cases where a column crosses the 1e-30 zero threshold."""
import random, sys
import numpy as np
sys.argv = [sys.argv[0]]
import judge as J
rng = random.Random(11)
wa_in, wa_cross, wb, wc = 0.0, [], 0.0, 0.0
for S in [('E', 'dt2E'), ('E', 'lapE'), ('dtE', 'curlB'), ('E', 'dtE'), ('E', 'B', 'dtB'), ('lapE', 'dt2E'), ('B', 'lapB')]:
    for mode in ('single', 'mixed'):
        M = J.build(S, rng, mode, 1.0, 'comp1', False)
        _, r0 = J.judge(M)
        for a in (1e-3, 0.37, 100.0, 1e5):
            D = np.diag([a * (1 + 0.5 * k) for k in range(M.shape[1])])
            ok1, r1 = J.judge(M @ D)
            n = np.linalg.norm(M @ D, axis=0)
            crossed = bool(np.any((n < J.ZERO) != (np.linalg.norm(M, axis=0) < J.ZERO)))
            if crossed:
                wa_cross.append(('+'.join(S), mode, a, '%.2e' % r0, '%.2e' % r1, ok1))
            else:
                wa_in = max(wa_in, abs(r1 - r0) / max(r0, 1e-16))
                if r0 > 1e-8:
                    wb = max(wb, abs(r1 - r0) / r0)
                else:
                    wc = max(wc, abs(r1 - r0))
print("no threshold crossing: max |r1-r0|/max(r0,1e-16) = %.2e" % wa_in)
print("threshold crossed in:", wa_cross)
print("no crossing, r0>1e-8: max rel change %.2e ; r0<=1e-8: max abs change %.2e" % (wb, wc))
