import sys, json, glob
import numpy as np
rows = []
for f in sys.argv[1:]:
    rows += json.load(open(f))
ok = [r for r in rows if r[0] is not None]
E = np.array([r[0] for r in ok])
print('runs', len(rows), 'ok', len(ok), 'failed', len(rows) - len(ok))
print('lowest 15 (search-stage best-scale energy, smooth sum R1=4,R2=9):', np.round(np.sort(E)[:15], 6).tolist())
for thr in (-8.6111, -8.61105, -8.6105, -8.6100, -8.605, -8.6, -8.5, -8.0):
    print('count E <', thr, int((E < thr).sum()))

from collections import Counter
c = Counter(round(e, 5) for e in E if e < -8.6)
print('classes below -8.6 (energy rounded to 1e-5: count):')
for k in sorted(c):
    print('  %.5f  %d' % (k, c[k]))
print('min over all endpoints: %.9f' % E.min())
