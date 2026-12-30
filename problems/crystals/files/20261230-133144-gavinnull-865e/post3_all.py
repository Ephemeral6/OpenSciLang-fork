"""Evaluate every stage-2 cell of search3g.py runs (not only one per energy level as in
post3.py) with the topic's Ewald tool.
usage: python post3_all.py CRYSTAL_PY RUN.json [RUN.json ...]
"""
import sys, json, subprocess, os, tempfile
from fractions import Fraction
import numpy as np

tool = sys.argv[1]
tmp = tempfile.mkdtemp()
for fn in sys.argv[2:]:
    d = json.load(open(fn))
    print('%s: %d stage-2 records' % (os.path.basename(fn), len(d['stage2'])))
    for r in d['stage2']:
        L = np.array(r['L2']); F = np.array(r['F2'])
        cell = [[str(Fraction(x).limit_denominator(10 ** 12)) for x in row] for row in L]
        atoms = [[str(Fraction(x % 1.0).limit_denominator(10 ** 12)) for x in row] for row in F]
        cf = os.path.join(tmp, 'c.json')
        json.dump(dict(cell=cell, atoms=atoms), open(cf, 'w'))
        out = subprocess.run([sys.executable, tool, 'energy', cf],
                             capture_output=True, text=True).stdout.strip()
        print('  k=%-6d e1=%.9f g1=%.1e e2=%.9f g2=%.1e -> %s'
              % (r['k'], r['e1'], r['g1'], r['e2'], r['g2'], out))
