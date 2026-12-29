#!/usr/bin/env python3
"""Mass of an LP solution in bins of width W on [A, B].  usage: python profile.py NAME A B W"""
import json, sys
import numpy as np

n, A, B, W = sys.argv[1], *map(float, sys.argv[2:5])
o = json.load(open(f'out/{n}.json'))
s = np.array(o['support'])
edges = np.arange(A, B + 1e-9, W)
h, _ = np.histogram(s[:, 0], bins=edges, weights=s[:, 1])
print(n, ' '.join(f'{e:.2f}:{m:.2f}' for e, m in zip(edges[:-1], h) if m > 0.005))
