# Reference values: 0S2/0S3 and 1S12/2S16/2S25 as quoted in record 20261227-015429-ephemeral6-b2ec (PREM, K13 Table 2);
# 1S11/2S17/3S26 from the stoneley-depth table. grav='B' is the adopted form, 'A' the sign-reversed negative control.
import sys, time
import numpy as np
sys.path.insert(0, '.')
import nm

ref = {(0, 2): 309.28, (0, 3): 468.56, (1, 12): 2555.09, (2, 16): 3443.51, (2, 25): 5398.30,
       (3, 26): 5620.47, (1, 11): 2347.534, (2, 17): 3657.406}


def run(l, f0, **kw):
    mod = nm.Model(f0 * 1e-6, **kw)
    out = mod.solve(l, (f0 - 40) * 1e-6, (f0 + 40) * 1e-6)
    return mod, out


for grav in ('B', 'A'):
    for (n, l), f0 in ref.items():
        t = time.time()
        mod, out = run(l, f0, grav=grav)
        fs = [o[0] * 1e6 for o in out]
        best = min(fs, key=lambda x: abs(x - f0)) if fs else np.nan
        print(grav, n, l, 'ref', f0, 'nearest', round(best, 3), 'diff', round(best - f0, 3),
              'all', [round(x, 2) for x in fs], '%.1fs' % (time.time() - t), flush=True)
    if grav == 'A':
        break
