"""Branch and bound: certify R(L) = E3^2/E6 < RSTAR for every lattice whose successive-minima basis
has Gram matrix in the region C = {1<=b<=4, b<=c<=6.25, |d|<=b/2, 0<=e,f<=1/2,
1+b+2(-e+d-f)>=0, 1+b+2(-e-d+f)>=0}  (x = (b,c,d,e,f)).

usage: python bnb.py NPROC [NSHARD SHARD]   (prints a JSON summary)
"""
import sys, json, time, os
import numpy as np
from multiprocessing import Pool

RSTAR = 17.222
W = np.array([1.0, 1.0, 2.0, 2.0, 2.0])
MIN_HALF = 2.0**-16
BATCH = 512


def outside(lo, hi):
    """True where the box lies entirely outside C (exact dyadic comparisons)."""
    b0, c0, d0, e0, f0 = lo.T
    b1, c1, d1, e1, f1 = hi.T
    out = (b0 > 4) | (c0 > 6.25) | (b1 < 1) | (c1 < 1) | (c1 < b0)
    out |= (d0 > b1/2) | (d1 < -b1/2)
    out |= (e1 < 0) | (e0 > 0.5) | (f1 < 0) | (f0 > 0.5)
    out |= (1 + b1 + 2*(-e0 + d1 - f0) < 0)
    out |= (1 + b1 + 2*(-e0 - d0 + f1) < 0)
    return out


def initial_boxes():
    hb = 0.125
    bs = 1 + hb + 2*hb*np.arange(12)            # [1,4]
    cs = 1 + hb + 2*hb*np.arange(21)            # [1,6.25]
    ds = -2 + hb + 2*hb*np.arange(16)           # [-2,2]
    es = np.array([0.125, 0.375])
    X = np.array(np.meshgrid(bs, cs, ds, es, es, indexing='ij')).reshape(5, -1).T
    D = np.tile(np.array([hb, hb, hb, 0.125, 0.125]), (len(X), 1))
    keep = ~outside(X - D, X + D)
    return X[keep], D[keep]


def run(args):
    X0, D0 = args
    import lat
    stack_X = [X0]
    stack_D = [D0]
    nev = nacc = ndisc = 0
    fails = []
    maxub_acc = -np.inf
    minhalf = np.inf
    nearR = 0.0
    while stack_X:
        X = np.concatenate(stack_X)
        D = np.concatenate(stack_D)
        stack_X, stack_D = [], []
        # process in batches, DFS-like: keep the work list bounded
        for s in range(0, len(X), BATCH):
            Xb, Db = X[s:s+BATCH], D[s:s+BATCH]
            out = outside(Xb - Db, Xb + Db)
            ndisc += int(out.sum())
            Xb, Db = Xb[~out], Db[~out]
            if len(Xb) == 0:
                continue
            ub, _ = lat.box_bound(Xb, Db)
            nev += len(Xb)
            acc = ub < RSTAR
            nacc += int(acc.sum())
            if acc.any():
                maxub_acc = max(maxub_acc, float(ub[acc].max()))
                minhalf = min(minhalf, float(Db[acc].max(axis=1).min()))
            Xr, Dr = Xb[~acc], Db[~acc]
            if len(Xr) == 0:
                continue
            j = np.argmax(Dr*W, axis=1)
            tiny = Dr[np.arange(len(Dr)), j] <= MIN_HALF
            for k in np.nonzero(tiny)[0]:
                fails.append([Xr[k].tolist(), Dr[k].tolist(), float(ub[~acc][k])])
            Xr, Dr, j = Xr[~tiny], Dr[~tiny], j[~tiny]
            if len(Xr) == 0:
                continue
            Dn = Dr.copy()
            Dn[np.arange(len(Dr)), j] *= 0.5
            off = np.zeros_like(Dr)
            off[np.arange(len(Dr)), j] = Dn[np.arange(len(Dr)), j]
            stack_X += [Xr - off, Xr + off]
            stack_D += [Dn, Dn]
    return dict(nev=nev, nacc=nacc, ndisc=ndisc, fails=fails, maxub_acc=maxub_acc, minhalf=minhalf)


if __name__ == '__main__':
    nproc = int(sys.argv[1])
    nshard = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    shard = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    X, D = initial_boxes()
    idx = np.arange(len(X))[shard::nshard]
    t0 = time.time()
    G = int(sys.argv[4]) if len(sys.argv) > 4 else 24
    ngroups = max(1, len(idx)//G)
    chunks = [(X[idx[g::ngroups]], D[idx[g::ngroups]]) for g in range(ngroups)]
    tot = dict(nev=0, nacc=0, ndisc=0, fails=[], maxub_acc=-np.inf, minhalf=np.inf)
    with Pool(nproc) as pool:
        for k, r in enumerate(pool.imap_unordered(run, chunks, chunksize=1)):
            for key in ('nev', 'nacc', 'ndisc'):
                tot[key] += r[key]
            tot['fails'] += r['fails']
            tot['maxub_acc'] = max(tot['maxub_acc'], r['maxub_acc'])
            tot['minhalf'] = min(tot['minhalf'], r['minhalf'])
            if (k+1) % 20 == 0:
                print('progress', k+1, len(chunks), tot['nev'], len(tot['fails']), '%.0fs' % (time.time()-t0), flush=True)
    tot['initial_boxes'] = int(len(idx))
    tot['seconds'] = time.time() - t0
    tot['nfails'] = len(tot['fails'])
    tot['fails'] = tot['fails'][:50]
    nsplit = tot['nev'] - tot['nacc'] - tot['nfails']
    tot['nsplit'] = nsplit
    tot['count_check'] = bool(tot['initial_boxes'] + 2*nsplit == tot['nev'] + tot['ndisc'])
    tot['verdict'] = 'PROVED on this shard: every box certified R < %.17g' % tot['maxub_acc'] if (tot['nfails'] == 0 and tot['count_check'] and tot['maxub_acc'] < RSTAR) else 'NOT PROVED'
    print(json.dumps(tot))
