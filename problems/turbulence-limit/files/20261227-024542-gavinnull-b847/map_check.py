"""Time-averaged azimuthal spectrum of u_z at the shell height vs the snapshot E(n).
usage: python -I map_check.py specth_map.dat.gz yplus SNAP_main.npz
Map: line1 variables, line2 zone i=Ni j=Nj, then Ni*Nj rows (i = n fastest), columns
lambda+, y+, nE_tt, nE_rr, nE_zz, ...;  sum_n col/n = variance without n=0."""
import sys, gzip
import numpy as np

fn, yp, snap = sys.argv[1], float(sys.argv[2]), sys.argv[3]
rows = {}
with gzip.open(fn, 'rt') as f:
    f.readline(); hdr = f.readline()
    ni = int(hdr.lower().split('i=')[1].split()[0].strip(','))
    k = 0
    for line in f:
        i = k % ni; k += 1
        if i >= 64:
            continue
        p = line.split()
        y = float(p[1])
        if 0.4 * yp < y < 2.5 * yp:
            rows.setdefault(y, np.zeros(64))[i] = float(p[4]) / (i + 1)
ys = np.array(sorted(rows))
E = np.array([rows[y] for y in ys])
j = np.searchsorted(ys, yp)
w = (yp - ys[j - 1]) / (ys[j] - ys[j - 1])
Emap = (1 - w) * E[j - 1] + w * E[j]
s = np.load(snap)
En = s['En']; Em0 = s['Em0']
print(f'{fn.split("/")[-1]}: y+ {yp:.3f} between {ys[j-1]:.3f} and {ys[j]:.3f} (w={w:.3f})')
print('  snapshot/time-avg E(n), n=1..8:', np.round(En[:8] / Emap[:8], 2))
print(f'  sum n=1..8 ratio {En[:8].sum()/Emap[:8].sum():.2f};  sum n=9..64 ratio {En[8:].sum()/Emap[8:].sum():.3f}')
print('  m=0 share of snapshot E(n), n=1..8:', np.round(Em0[:8] / En[:8], 2))
