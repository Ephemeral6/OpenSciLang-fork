#!/usr/bin/env python3
"""Write the LP configurations used in the record (cfg/*.json).  usage: python make_cfgs.py lat.json"""
import json, sys, os
import numpy as np
from caps import cap

lat = json.load(open(sys.argv[1]))
os.makedirs('cfg', exist_ok=True)
REP = [0.98, 1.0, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.3, 2.5]
EDG3 = [0.7, 1.2, 1.5, 1.62, 1.78, 1.9, 2.05, 2.5, 3.0, 4.0]
EDG2 = [0.7, 1.2, 1.85, 2.2, 2.8, 3.2, 4.0]


def base(dim, R, **kw):
    c = {'dim': dim, 'R': R, 'r_lo': 0.70, 'r_shell_max': 1.12, 'h_shell': 0.002, 'h_box': 0.01, 'r_box2': 3.0, 'h_box2': 0.02,
         'report_r': REP, 'energy_edges': EDG3 if dim == 3 else EDG2}
    c.update(kw)
    return c


def windows(dim, d, rmax=1.8, step=0.02):
    out = []
    r1s = np.round(np.arange(d, rmax, step), 6)
    for r1 in r1s:
        for r2 in np.round(np.arange(r1 + step, rmax + 1e-9, step), 6):
            K = cap(dim, d, r1, r2)
            if np.isfinite(K):
                out.append([float(r1), float(r2), K])
    # also windows starting exactly at d (cumulative counts) on a finer grid near the first shell
    for r2 in np.round(np.arange(d + 0.002, min(d * 1.2, rmax), 0.002), 6):
        K = cap(dim, d, d, r2)
        if np.isfinite(K):
            out.append([float(d), float(r2), K])
    return out


cfgs = {}
# R scan, base LP
for dim in (2, 3):
    for R in (2.0, 3.0, 4.0, 6.0, 8.0, 10.0):
        cfgs[f'base{dim}_R{R:g}'] = base(dim, R)
# hard core + caps (3D: proved hard core 0.738863 (record d058) and conditional larger values)
for d in (0.738863, 0.85, 0.90, 0.93, 0.95, 0.96, 0.97):
    w = windows(3, d)
    cfgs[f'caps3_d{d:g}'] = base(3, 8.0, r_lo=d, windows=w)
    cfgs[f'hc3_d{d:g}'] = base(3, 8.0, r_lo=d)
for d in (0.90, 0.95, 0.98):
    cfgs[f'caps2_d{d:g}'] = base(2, 8.0, r_lo=d, windows=windows(2, d))
# hypothetical: first shell capped at 12 (3D) / 6 (2D) without hard core (NOT a theorem)
cfgs['cap12only3'] = base(3, 8.0, windows=[[0.0, 1.25, 12.0]])
cfgs['cap6only2'] = base(2, 8.0, windows=[[0.0, 1.35, 6.0]])
# oracle: pair distribution fixed to the lattice one up to fix_upto
for name, dim, cuts in (('hcp', 3, [1.2, 1.5, 1.62, 1.75, 1.9, 2.0, 2.25, 2.5]),
                        ('fcc', 3, [1.2, 1.5, 1.75, 2.0, 2.25, 2.5]),
                        ('tri', 2, [1.2, 1.85, 2.2, 2.8])):
    sh = lat[name]['shells_lt4']
    for u in cuts:
        fixed = [[r, n] for r, n in sh if r <= u]
        cfgs[f'oracle_{name}_{u:g}'] = base(dim, 8.0, fixed_shells=fixed, fix_upto=u)
for k, v in cfgs.items():
    json.dump(v, open(f'cfg/{k}.json', 'w'))
print(len(cfgs), 'configs;', 'windows per caps3:', {k: len(v.get('windows', [])) for k, v in cfgs.items() if k.startswith('caps')})
