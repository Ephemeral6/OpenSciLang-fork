"""1-km cumulative FD kernels (fv, M2) for d=1..1100 km, eps=1e-3, rtol=1e-12."""
import json
import numpy as np
from multiprocessing import Pool
import love as L
from love import Model, love, R_CMB

L.RT = dict(rtol=1e-12, atol=1e-16, method='DOP853')
OM = 2 * np.pi * 1.93227362 / 86400.0
EPS = 1e-3


def one(d):
    v = {}
    for s in (1, -1):
        v[s] = love(Model([(R_CMB, R_CMB + d, np.exp(s * EPS))], 'fv'), omega_si=OM)
    return d, (v[1]['h'] - v[-1]['h']) / (2 * EPS), (v[1]['k'] - v[-1]['k']) / (2 * EPS)


if __name__ == '__main__':
    ds = [float(d) for d in range(1, 1101)]
    with Pool(16) as p:
        out = p.map(one, ds, chunksize=8)
    json.dump(out, open('kern_fine.json', 'w'))
    print('done')
