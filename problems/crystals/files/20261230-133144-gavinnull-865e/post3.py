"""Summarise a search3g.py run and evaluate the best distinct structures with the
topic's Ewald tool (crystal.py energy FILE: energy per atom at the best scale).
usage: python post3.py RUN.json [NBEST]
"""
import sys, json, subprocess, os
from fractions import Fraction
import numpy as np

d = json.load(open(sys.argv[1]))
nb = int(sys.argv[2]) if len(sys.argv) > 2 else 4
print('starts %d, relaxed without error %d, start kinds (generic, layered, anisotropic) %s'
      % (d['nstart'], d['n_ok'], d['kinds']))
print('relaxation errors (first 20):', d['errors'])
print('stage-1 (rc=%.1f shifted-force) energy levels, rounded to 1e-5, lowest 25:' % d['rc1'])
for k, v in d['stage1_hist'][:25]:
    print('   %.5f  %6d' % (k, v))
print('stage 2 (rc=%.1f): %d records' % (d['rc2'], len(d['stage2'])))
seen = []
here = os.path.dirname(os.path.abspath(__file__))
for r in d['stage2']:
    key = round(r['e2'], 7)
    if key in [s[0] for s in seen]:
        continue
    seen.append((key, r))
    if len(seen) >= nb:
        break
for key, r in seen:
    L = np.array(r['L2']); F = np.array(r['F2'])
    cell = [[str(Fraction(x).limit_denominator(10 ** 12)) for x in row] for row in L]
    atoms = [[str(Fraction(x % 1.0).limit_denominator(10 ** 12)) for x in row] for row in F]
    fn = '%s_cand%d.json' % (os.path.basename(sys.argv[1])[:-5], len([1 for s in seen if s[0] <= key]))
    json.dump(dict(cell=cell, atoms=atoms), open(fn, 'w'))
    out = subprocess.run([sys.executable, os.path.join(here, 'crystal.py'), 'energy', fn],
                         capture_output=True, text=True).stdout.strip()
    print('e2=%.9f  max|grad|=%.1e  kind=%d  nn-shell fingerprint %s' % (r['e2'], r['g2'], r['kind'], r['fp'][0][:12]))
    print('   %s -> crystal.py energy: %s' % (fn, out))
