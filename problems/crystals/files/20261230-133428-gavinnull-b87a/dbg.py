import numpy as np, sys
from coupled import X, lib, ptr
L = np.array([float(x) for x in sys.argv[1:7]]); lib.set_lat(ptr(L)); H = L[5]
rng = np.random.default_rng(1)
cnt = np.zeros(4, int); best = -1e9
for s in range(20000):
    y = rng.random(6)
    if y[5] < y[2]: y[2], y[5] = y[5], y[2]
    f1, f2 = y[:3], y[3:]
    hs = [f1[2] * H, (f2[2] - f1[2]) * H, H - f2[2] * H]
    ok1 = max(hs) <= 1.35; ok2 = min(hs) <= 0.54
    mqs = [X(f)[1] for f in (f1, f2 - f1, -f2)]
    ok3 = min(mqs) >= 0.735
    cnt += [ok1, ok2, ok3, ok1 and ok2 and ok3]
print(cnt)
