#!/usr/bin/env python3
"""Tabulate out/*.json (LP values, cumulative masses, energy windows) next to the lattices."""
import glob, json, os, sys
import numpy as np

lat = json.load(open('lat.json'))
E_REF = {2: lat['tri']['E'], 3: lat['hcp']['E']}
REF_NAME = {2: 'tri', 3: 'hcp'}


def lattice_cum(name, r):
    return sum(n for s, n in lat[name]['shells_lt4'] if s <= r)


rows = []
for p in sorted(glob.glob('out/*.json')):
    o = json.load(open(p))
    if 'E' not in o:
        print(os.path.basename(p), 'FAILED', o.get('message'))
        continue
    if o['minF'] < -2e-6:  # same filter as compact.py: not converged
        continue
    rows.append((os.path.basename(p)[:-5], o))

base = {}
for n, o in rows:
    if n in ('base2_R8', 'base3_R8'):
        base[o['cfg']['dim']] = o['E']

print('name                     dim  R    E_LP          minF       supp_min  N(1.05) N(1.2)  N(1.5)  N(1.6)  N(1.8)  N(2.0)  gap_to_ref  closed%')
for n, o in rows:
    d = o['cfg']['dim']
    c = o['cumulative']
    g = E_REF[d] - o['E']
    cl = ''
    if d in base and o['cfg']['R'] == 8.0:
        g0 = E_REF[d] - base[d]
        cl = f'{100 * (o["E"] - base[d]) / g0:7.1f}' if abs(g0) > 1e-9 else ''
    print(f'{n:24s} {d:2d} {o["cfg"]["R"]:4g}  {o["E"]:12.6f}  {o["minF"]:9.1e}  {o["support_min"]:8.4f}  '
          f'{c["1.05"]:6.2f}  {c["1.2"]:6.2f}  {c["1.5"]:6.2f}  {c["1.6"]:6.2f}  {c["1.8"]:6.2f}  {c["2.0"]:6.2f}  {g:10.6f}  {cl}')
print()
for nm in ('tri', 'fcc', 'hcp'):
    print(f'{nm:5s} E = {lat[nm]["E"]:.7f}  nn = {lat[nm]["scale_nn"]:.6f}  N(r) at 1.05,1.2,1.5,1.6,1.8,2.0:',
          [lattice_cum(nm, r) for r in (1.05, 1.2, 1.5, 1.6, 1.8, 2.0)])
print()
print('lattice energy windows (same edges): count, 1/2 sum V')
for nm, edges in (('tri', [0.7, 1.2, 1.85, 2.2, 2.8, 3.2, 4.0]), ('fcc', [0.7, 1.2, 1.5, 1.62, 1.78, 1.9, 2.05, 2.5, 3.0, 4.0]),
                  ('hcp', [0.7, 1.2, 1.5, 1.62, 1.78, 1.9, 2.05, 2.5, 3.0, 4.0])):
    sh = lat[nm]['shells_lt4']
    parts = []
    for a, b in zip(edges[:-1], edges[1:]):
        cnt = sum(n for s, n in sh if a <= s < b)
        en = sum(0.5 * n * (s ** -12 - 2 * s ** -6) for s, n in sh if a <= s < b)
        parts.append(f'[{a},{b}):{cnt}/{en:.3f}')
    rest = lat[nm]['E'] - sum(0.5 * n * (s ** -12 - 2 * s ** -6) for s, n in sh if s < edges[-1])
    print(nm, ' '.join(parts), f'beyond:{rest:.3f}')
print()
print('energy windows [a, b): mass, 1/2 int V dnu')
for n, o in rows:
    if n.startswith('base') and o['cfg']['R'] not in (8.0, 20.0):
        continue
    print(n, ' '.join(f'[{w[0]},{w[1]}):{w[2]:.2f}/{w[3]:.3f}' if w[1] != 'R..inf' else f'tail:{w[3]:.3f}'
                      for w in o['energy_windows']))
