#!/usr/bin/env python3
"""Group the support of each LP solution into peaks: (from, to, mass, mean radius), r < RMAX.
usage: python peaks.py NAME [NAME ...]   (reads out/NAME.json)"""
import json, sys
import numpy as np

RMAX = 2.7
for n in sys.argv[1:]:
    o = json.load(open(f'out/{n}.json'))
    s = np.array(o['support'])
    s = s[(s[:, 0] < RMAX) & (s[:, 1] > 1e-5)]
    cl, cur = [], [s[0]]
    for r in s[1:]:
        if r[0] - cur[-1][0] < 0.025:
            cur.append(r)
        else:
            cl.append(np.array(cur))
            cur = [r]
    cl.append(np.array(cur))
    print(f'{n}: E = {o["E"]:.6f}, background density rho = {o["rho"]:.4f}')
    for c in cl:
        m = c[:, 1].sum()
        if m > 0.05:
            print(f'   [{c[0, 0]:.3f}, {c[-1, 0]:.3f}]  mass {m:7.3f}  mean r {(c[:, 0] * c[:, 1]).sum() / m:.4f}')
