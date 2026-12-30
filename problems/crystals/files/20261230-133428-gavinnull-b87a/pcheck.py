import sys, numpy as np
from plp import bound
L = [float(x) for x in sys.argv[1:7]]
for K, it in ((1, 25), (1, 120), (2, 120)):
    r = bound(L, K, iters=it)
    print('K=%d iters=%d B=%.6f' % (K, it, r[0]), flush=True)
