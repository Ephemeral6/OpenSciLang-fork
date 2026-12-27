#!/usr/bin/env python3
"""Extract the time-averaged azimuthal spectrum of u_z near a given y+ from a
Rome specth_map file (README: line 1 variables = lz+,y+,w,v,u,T,p; line 2 zone i=Ni j=Nj;
rows with mode n = 1..Ni fastest; column 5 = n E_zz+; sum_n col/n = variance w/o n=0).
Usage: python -I map_extract.py MAP.dat.gz YPLUS NMAX OUT.npz
Stores E_zz(n) = col5/n for n = 1..NMAX linearly interpolated in y+ to YPLUS, plus the
full-n sum (variance without n = 0) at the two bracketing rows.
"""
import gzip, re, sys
import numpy as np

src, yq, nmax, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
f = gzip.open(src, 'rt')
h1 = f.readline(); h2 = f.readline()
assert 'variables' in h1.lower(), h1
m = re.search(r'i\s*=\s*(\d+)\s*,?\s*j\s*=\s*(\d+)', h2, re.I)
Ni, Nj = int(m.group(1)), int(m.group(2))
rows = []          # (y+, E[1..nmax], total)
for j in range(Nj):
    block = np.loadtxt([f.readline() for _ in range(Ni)])
    y = block[0, 1]
    assert np.all(block[:, 1] == y)
    n = np.arange(1, Ni + 1)
    E = block[:, 4] / n
    rows.append((y, E[:nmax].copy(), E.sum(), block[:nmax, 0].copy()))
ys = np.array([r[0] for r in rows])
o = np.argsort(ys)
ys = ys[o]
k = np.searchsorted(ys, yq)
lo, hi = rows[o[k - 1]], rows[o[k]]
t = (yq - lo[0]) / (hi[0] - lo[0])
E = (1 - t) * lo[1] + t * hi[1]
tot = (1 - t) * lo[2] + t * hi[2]
print('Ni Nj', Ni, Nj, 'bracketing y+', lo[0], hi[0], 't %.3f' % t, 'var(no n=0) %.5f' % tot)
print('lambda+ of n=1..3', lo[3][:3])
np.savez(out, E=E, tot=tot, y_lo=lo[0], y_hi=hi[0], Ni=Ni)
