#!/usr/bin/env python3
"""Does the returned solution of a hard-core-only run satisfy every window cap of a caps run?
This is only a feasibility check of a candidate (window masses vs caps); it checks no objective
bound and says nothing about optimality of the capped LP.  usage: python check_caps.py out/hc3_d0.738863.json cfg/caps3_d0.738863.json"""
import json, sys
import numpy as np
from pairlp import build_basis

o = json.load(open(sys.argv[1]))
capcfg = json.load(open(sys.argv[2]))
basis, nfix = build_basis(o['cfg'])
cen = basis.centres()
w = np.zeros(basis.n)
for c, m in o['support']:
    w[np.argmin(np.abs(cen - c))] += m
worst = (-np.inf, None)
for r1, r2, K in capcfg['windows']:
    mass = basis.window(r1, r2) @ w
    if mass - K > worst[0]:
        worst = (mass - K, (r1, r2, K, mass))
print('windows checked:', len(capcfg['windows']))
print('max (mass - cap) = %.4f at window [%.6f, %.6f], cap %g, mass %.4f' % (worst[0], *worst[1]))
print('all caps satisfied' if worst[0] <= 1e-9 else 'some cap violated')
