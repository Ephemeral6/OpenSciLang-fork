"""Rescore every endpoint whose search-stage energy is below THR with the accurate smooth
sum (R1, R2); report min and the search-vs-accurate difference. Usage: rescore.py THR R1 R2 files"""
import sys, json, numpy as np
sys.path.insert(0, '.')
from ljsearch import *
from multiprocessing import Pool
thr, R1, R2 = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
rows = []
for f in sys.argv[4:]:
    rows += [r for r in json.load(open(f)) if r[0] is not None and r[0] < thr]
def work(r):
    return r[0], best_scale_energy_smooth(np.array(r[2]), np.array(r[3]), R1, R2)
if __name__ == '__main__':
    with Pool(12) as p:
        out = p.map(work, rows, chunksize=4)
    out = np.array(out)
    print('endpoints rescored:', len(out))
    if len(out):
        print('accurate min %.12f  max %.12f' % (out[:, 1].min(), out[:, 1].max()))
        d = out[:, 0] - out[:, 1]
        print('search-minus-accurate: min %.2e max %.2e' % (d.min(), d.max()))
        print('count accurate < -8.611070459371 - 1e-9:', int((out[:, 1] < -8.611070459371 - 1e-9).sum()))
