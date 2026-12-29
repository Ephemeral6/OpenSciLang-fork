#!/usr/bin/env python3
"""Second batch: HiGHS reruns of runs where the interior-point solver diverged, hypothetical
coordination caps with several windows, and larger support radius R for robustness."""
import json, os

def load(n):
    return json.load(open(f'cfg/{n}.json'))

def save(n, c):
    json.dump(c, open(f'cfg/{n}.json', 'w'))

for n in ('caps3_d0.738863', 'oracle_tri_1.2', 'oracle_fcc_2.25'):
    c = load(n)
    c['solver'] = 'highs'
    save(n + '_highs', c)

b8 = load('base3_R8')
for w in (1.1, 1.2, 1.3, 1.4, 1.5):
    c = dict(b8, windows=[[0.0, w, 12.0]])
    save(f'cap12w3_{w:g}', c)
c = dict(b8, windows=[[0.0, 1.2, 12.0], [0.0, 1.5, 18.0]])
save('cap12_18_3', c)

for R in (14.0, 20.0):
    for dim in (2, 3):
        c = load(f'base{dim}_R8')
        c['R'] = R
        save(f'base{dim}_R{R:g}', c)
for n in ('cap12only3', 'oracle_hcp_1.2', 'oracle_hcp_1.5', 'caps3_d0.97', 'caps3_d0.95', 'oracle_tri_1.2'):
    c = load(n)
    c['R'] = 14.0
    save(n + '_R14', c)
print('ok')
