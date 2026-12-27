"""Extrapolate the block-resolved M eigenvalues of msect_m*_ref*.json to h -> 0.
Stdlib only.  Fits lambda(m) = a + b/m (two or more meshes, least squares) and
a + b/m + c/m^2 (three or more); prints a for several subsets so that the spread
can be read as a rough error estimate.  Numerical evidence, not a bound.

python extrap.py msect_m12_ref4.json msect_m16_ref4-8.json ...
"""
import json, sys
from fractions import Fraction
from itertools import combinations

# record kelvin-m-triplet, rigorous intervals for the lowest value of each block
BOUNDS = {'+-+ R=+1': (1.973, 2.078), '++-/---': (2.100, 2.1796), '+-- R=-1': (2.1808, 2.293),
          '-++ R=+1': (2.295, 2.452), '-+- R=-1': (2.410, 2.517), '+++/--+': (2.454, None)}


def label(c):
    # msect.py labels a 2-dim cluster only if tr(sx sy) = +2 separates it from two singlets
    return c['label'] or f'unlabelled dim {c["dim"]}'


def lsq(ms, ys, deg):
    rows = [[Fraction(1)] + [Fraction(1, m) ** k for k in range(1, deg + 1)] for m in ms]
    n = deg + 1
    A = [[sum(r[i] * r[j] for r in rows) for j in range(n)] for i in range(n)]
    b = [sum(r[i] * Fraction(y) for r, y in zip(rows, ys)) for i in range(n)]
    for i in range(n):                      # Gauss-Jordan, exact
        p = A[i][i]
        A[i] = [x / p for x in A[i]]; b[i] /= p
        for k in range(n):
            if k != i:
                f = A[k][i]
                A[k] = [x - f * y for x, y in zip(A[k], A[i])]; b[k] -= f * b[i]
    return float(b[0])


data = {}
for path in sys.argv[1:]:
    d = json.load(open(path))
    first = {}
    for c in d['sectors']['110']['clusters']:
        first.setdefault(label(c), c['values'][0])
    data[d['m']] = first
    data[d['m']]['_X5'] = d['sectors']['100']['eig'][4]
    data[d['m']]['_R1'] = d['sectors']['111']['eig'][0]
    data[d['m']]['_G4'] = d['sectors']['000']['eig'][3]
ms = sorted(data)
print('meshes', ms)
keys = list(BOUNDS) + ['_X5', '_R1', '_G4']
print(f'{"block":10s} ' + ' '.join(f'm={m:<7d}' for m in ms) + '  a+b/m (last2, all)  a+b/m+c/m^2 (last3, all)   record interval')
est = {}
for k in keys:
    ys = [data[m][k] for m in ms]
    f1 = [lsq(ms[-2:], ys[-2:], 1), lsq(ms, ys, 1)]
    f2 = [lsq(ms[-3:], ys[-3:], 2), lsq(ms, ys, 2)] if len(ms) >= 3 else []
    allfits = f1 + f2
    est[k] = (min(allfits), max(allfits))
    lo, hi = BOUNDS.get(k, (None, None))
    inside = ''
    if k in BOUNDS:
        inside = 'inside' if all((lo is None or v > lo) and (hi is None or v < hi) for v in allfits) else 'NOT inside'
        iv = f'({lo}, {hi if hi else "inf"})'
    else:
        iv = ''
    print(f'{k:10s} ' + ' '.join(f'{y:9.6f}' for y in ys) + '   ' + ' '.join(f'{v:.4f}' for v in f1)
          + '    ' + ' '.join(f'{v:.4f}' for v in f2) + f'   {iv} {inside}')
print('ordering of the extrapolated block values (per M arm):')
order = sorted(BOUNDS, key=lambda k: est[k][0])
print('   ' + ' < '.join(f'{k} [{est[k][0]:.3f},{est[k][1]:.3f}]' for k in order))
gap = [data[m]['-+- R=-1'] - data[m]['-++ R=+1'] for m in ms]
print('-+- minus -++ at each mesh:', ' '.join(f'{g:.4f}' for g in gap))
