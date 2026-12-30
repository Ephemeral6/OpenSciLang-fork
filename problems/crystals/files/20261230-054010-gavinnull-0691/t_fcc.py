"""B&B on the single initial box containing FCC (1,1,1/2,1/2,1/2), with diagnostics of
every failed box.  Usage: python3 t_fcc.py RSTAR MINLOG2"""
import os
import sys
import time
import numpy as np
os.environ['BNB_VERBOSE'] = '0'
sys.argv = ['bnb.py', '1', sys.argv[1] if len(sys.argv) > 1 else '17.222', sys.argv[2] if len(sys.argv) > 2 else '17']
import bnb
import lat

FCC = np.array([1.0, 1.0, 0.5, 0.5, 0.5])
FAILS = []
_box_bound = lat.box_bound


def box_bound(xc, dl, rstar):
    # same failure test as bnb.work, recorded for every failed box
    r = _box_bound(xc, dl, rstar)
    bad = ~(r['bound'] < rstar)
    xb, db, sc, bd = xc[bad], dl[bad], r['score'][bad], r['bound'][bad]
    fin = np.isfinite(bd) & (sc.max(axis=1) > 0)
    ax = np.where(fin, np.argmax(sc, axis=1), np.argmax(db * bnb.WGT, axis=1))
    wax = db[np.arange(len(db)), ax]
    tiny = wax < bnb.MINW
    for k in np.nonzero(tiny)[0]:
        FAILS.append((xb[k], db[k], wax[k], bd[k]))
    return r


lat.box_bound = box_bound
xc = np.array([[1.125, 1.125, 0.375, 0.375, 0.375]])
dl = np.full((1, 5), 0.125)
t = time.time()
st = bnb.work((xc, dl))
sec = time.time() - t
del st['fails']
print(st, round(sec, 1))
x = np.array([f[0] for f in FAILS])
d = np.array([f[1] for f in FAILS])
gap = np.maximum(np.abs(x - FCC) - d, 0).max(axis=1)   # sup-norm distance from box to FCC
print('recorded fails', len(FAILS), '== failed:', len(FAILS) == st['failed'])
print('fails containing FCC', int((gap == 0).sum()))
print('max sup-distance box->FCC', gap.max())
print('half-width on split axis: min', min(f[2] for f in FAILS), 'max', max(f[2] for f in FAILS))
print('max half-width over coords: min', d.max(axis=1).min(), 'max', d.max(axis=1).max())
print('fail bounds: min', min(f[3] for f in FAILS), 'max', max(f[3] for f in FAILS))
