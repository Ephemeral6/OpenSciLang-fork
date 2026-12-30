import numpy as np, ctypes as C, sys
from plp import lib, ptr
L = np.array([float(x) for x in sys.argv[1:7]]); lib.set_lat(ptr(L))
G = 30; best = (-1e9, None)
for i in range(G):
    for j in range(G):
        for k in range(G):
            f = np.array([(i + .5) / G, (j + .5) / G, (k + .5) / G]); mq = C.c_double()
            x = lib.xval(ptr(f), C.byref(mq))
            if mq.value >= 0.735 and x > best[0]: best = (x, f, mq.value)
print('max X on grid (minq>=0.735): %.5f at %s minq %.4f ; S=%.5f' % (best[0], best[1], best[2], lib.sval()))
