#!/usr/bin/env python3
"""Collect out/*.json into one compact results.json (supports kept only for base runs).
Runs whose final min F < -2e-6 (cutting-plane loop not converged; pairlp.py still writes E)
are excluded and listed on stdout; see manifest.txt."""
import glob, json, os

TOL = 2e-6
res = {}
for p in sorted(glob.glob('out/*.json')):
    n = os.path.basename(p)[:-5]
    o = json.load(open(p))
    if 'E' not in o:
        res[n] = {'status': o.get('message')}
        continue
    if o['minF'] < -TOL:
        print('excluded (not converged):', n, 'E =', o['E'], 'min F =', o['minF'])
        continue
    cfg = dict(o['cfg'])
    if 'windows' in cfg:
        cfg['windows'] = f'{len(cfg["windows"])} windows (regenerate with make_cfgs.py)'
    r = {k: o[k] for k in ('E', 'minF', 'rho', 'G0', 'support_min', 'cumulative', 'energy_windows')}
    r['cfg'] = cfg
    if n.startswith('base'):
        r['support'] = [[round(a, 4), round(b, 6)] for a, b in o['support'] if b > 1e-6]
    res[n] = r
json.dump(res, open('results.json', 'w'), indent=0)
print(len(res), 'runs')
