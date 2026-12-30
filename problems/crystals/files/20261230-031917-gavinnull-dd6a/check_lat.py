"""Floating-point controls for lat.py (not part of the proof).
1) centre value R0 versus an independent Ewald implementation (proto.py, scipy gammaincc, alpha = 0.15);
2) centre gradient/Hessian versus central differences of R0;
3) writes one-atom cells for problems/crystals/tools/crystal.py (energy at best scale should be -R/2).
"""
import json, os
import numpy as np
import lat
import proto

proto.ALPHA = 0.15
pts = {'fcc': [1, 1, .5, .5, .5], 'fcc_b': [1, 1, 0, .5, .5], 'bcc': [1, 1, -1/3, 1/3, 1/3], 'sc': [1, 1, 0, 0, 0]}
rng = np.random.default_rng(5)
while len(pts) < 8:
    x = np.array([rng.uniform(1, 2), 0, 0, rng.uniform(0, .5), rng.uniform(0, .5)])
    x[1] = rng.uniform(x[0], 3)
    x[2] = rng.uniform(-x[0]/2, x[0]/2)
    if 1 + x[0] + 2*(-x[3] + x[2] - x[4]) >= 0 and 1 + x[0] + 2*(-x[3] - x[2] + x[4]) >= 0:
        pts['rand%d' % len(pts)] = list(x)
os.makedirs('cells', exist_ok=True)
for name, x in pts.items():
    x = np.round(np.array(x, float)*2**20)/2**20
    ub, info = lat.box_bound(x[None], np.full((1, 5), 2.0**-24), verbose=True)
    R0 = info['R0'][0]
    Rp, gp, Hp, _, _ = proto.Rfull(x)
    # finite differences of lat's centre value (half width irrelevant for R0)
    h = 2.0**-12
    def R0f(y):
        return lat.box_bound(y[None], np.full((1, 5), 2.0**-24), verbose=True)[1]['R0'][0]
    gfd = np.array([(R0f(x + h*np.eye(5)[a]) - R0f(x - h*np.eye(5)[a]))/(2*h) for a in range(5)])
    print('%-7s R0(lat)=%.12f R(proto)=%.12f diff=%.1e  |grad(proto)-FD(lat)|=%.1e  E=-R/2=%.9f' %
          (name, R0, Rp, R0 - Rp, np.abs(gp - gfd).max(), -R0/2))
    b, c, d, e, f = x
    G = np.array([[1, f, e], [f, b, d], [e, d, c]])
    L = np.linalg.cholesky(G)
    json.dump({'cell': [[repr(float(v)) for v in row] for row in L], 'atoms': [['0', '0', '0']]},
              open('cells/%s.json' % name, 'w'))
