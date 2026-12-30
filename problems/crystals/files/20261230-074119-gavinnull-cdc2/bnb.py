"""Branch and bound over the reduced region
  C0 = {1 <= b <= 4, b <= c <= 25/4, |d| <= b/2, 0 <= e, f <= 1/2,
        1 + b - 2e + 2d - 2f >= 0, 1 + b - 2e - 2d + 2f >= 0}
proving R(L) < RSTAR.  Usage: python3 bnb.py NPROC RSTAR [MINLOG2]"""
import os
import sys
import json
import time
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
from multiprocessing import Pool

RSTAR = float(sys.argv[2]) if len(sys.argv) > 2 else 17.222
MINW = 2.0 ** -(int(sys.argv[3]) if len(sys.argv) > 3 else 17)
BATCH = 96
WGT = np.array([1.0, 1.0, 2.0, 2.0, 2.0])
VERBOSE = os.environ.get('BNB_VERBOSE') == '1'
# o-16 change: boxes inside the balls |x - x0|_2 <= BALL_T about the six FCC
# representatives are left to the local lemma (local.py) and not evaluated here.
REPS = np.array([[1, 1, .5, .5, .5], [1, 1, 0, .5, .5], [1, 1, -.5, 0, .5],
                 [1, 1, -.5, .5, 0], [1, 1, .5, 0, .5], [1, 1, .5, .5, 0]])
BALL_T = float(os.environ.get('BALL_T', 5.0 / 512))     # default 0.009765625
BALL_T2 = BALL_T * BALL_T                # exact for the dyadic radii used (5/512, 2^-k)
assert BALL_T in (5.0 / 512,) or BALL_T == 2.0 ** round(np.log2(BALL_T))


def outside(xc, dl):
    """True if the whole box violates one linear constraint of C0 (exact: dyadic)."""
    lo, hi = xc - dl, xc + dl
    b, c, d, e, f = [(lo[:, a], hi[:, a]) for a in range(5)]
    g = [c[1] - b[0],                       # c - b
         b[1] / 2 - d[0],                   # b/2 - d
         b[1] / 2 + d[1],                   # b/2 + d
         1 + b[1] - 2 * e[0] + 2 * d[1] - 2 * f[0],
         1 + b[1] - 2 * e[0] - 2 * d[0] + 2 * f[1]]
    out = np.zeros(len(xc), dtype=bool)
    for v in g:
        out |= v < 0
    return out


def initial():
    bs = np.arange(1.125, 4.0, 0.25)
    cs = np.arange(1.125, 6.25, 0.25)
    ds = np.arange(-1.875, 2.0, 0.25)
    es = np.array([0.125, 0.375])
    g = np.array(np.meshgrid(bs, cs, ds, es, es, indexing='ij')).reshape(5, -1).T
    dl = np.full_like(g, 0.125)
    keep = ~outside(g, dl)
    return g[keep], dl[keep]


def inball(xc, dl):
    """True if the whole box lies in a closed Euclidean ball of radius BALL_T about one
    FCC representative.  Box data and centres are dyadic with few bits, so the sum of
    squares below is computed exactly in double precision; BALL_T2 is exact."""
    res = np.zeros(len(xc), dtype=bool)
    for x0 in REPS:
        far = np.abs(xc - x0) + dl
        res |= (far * far).sum(axis=1) <= BALL_T2
    return res


def work(args):
    import lat
    xc0, dl0 = args
    stack_x = [xc0]
    stack_d = [dl0]
    st = dict(evaluated=0, passed=0, split=0, failed=0, discarded=0, maxpass=0.0,
              minw_pass=1.0, negdef=0, fails=[], inball=0)
    nb = 0
    while stack_x:
        # depth first: take up to BATCH boxes from the top of the stack
        X, D = stack_x.pop(), stack_d.pop()
        if len(X) > BATCH:
            stack_x.append(X[BATCH:])
            stack_d.append(D[BATCH:])
            X, D = X[:BATCH], D[:BATCH]
        ib = inball(X, D)
        st['inball'] += int(ib.sum())
        X, D = X[~ib], D[~ib]
        if len(X) == 0:
            continue
        for i in range(1):
            xc, dl = X, D
            r = lat.box_bound(xc, dl, RSTAR)
            st['evaluated'] += len(xc)
            nb += 1
            if VERBOSE and nb % 200 == 0:
                print('progress', st['evaluated'], st['passed'], st['failed'], 'stack',
                      sum(len(s) for s in stack_x), 'minw', float(dl.min()), file=sys.stderr, flush=True)
            ok = r['bound'] < RSTAR
            st['passed'] += int(ok.sum())
            st['negdef'] += int((ok & r['negdef']).sum())
            if ok.any():
                st['maxpass'] = max(st['maxpass'], float(r['bound'][ok].max()))
                st['minw_pass'] = min(st['minw_pass'], float((dl[ok] * WGT).max(axis=1).min()))
            bad = ~ok
            if not bad.any():
                continue
            xb, db, sc = xc[bad], dl[bad], r['score'][bad]
            fin = np.isfinite(r['bound'][bad]) & (sc.max(axis=1) > 0)
            ax = np.where(fin, np.argmax(sc, axis=1), np.argmax(db * WGT, axis=1))
            tiny = db[np.arange(len(db)), ax] < MINW
            if tiny.any():
                st['failed'] += int(tiny.sum())
                for k in np.nonzero(tiny)[0][:20]:
                    st['fails'].append([xb[k].tolist(), db[k].tolist(), float(r['bound'][bad][k])])
            xb, db, ax = xb[~tiny], db[~tiny], ax[~tiny]
            st['split'] += len(xb)
            h = db.copy()
            h[np.arange(len(h)), ax] *= 0.5
            off = np.zeros_like(h)
            off[np.arange(len(h)), ax] = h[np.arange(len(h)), ax]
            nx = np.concatenate([xb - off, xb + off])
            nd = np.concatenate([h, h])
            o = outside(nx, nd)
            st['discarded'] += int(o.sum())
            stack_x.append(nx[~o])
            stack_d.append(nd[~o])
    return st


def main():
    nproc = int(sys.argv[1])
    t0 = time.time()
    g, dl = initial()
    if os.environ.get('ONLY_REP1') == '1':      # negative control: boxes whose closure contains REPS[0]
        m = (np.abs(g - REPS[0]) <= dl).all(axis=1)
        g, dl = g[m], dl[m]
    n0 = len(g)
    # chunks of 8 neighbouring boxes
    chunks = [(g[i:i + 8], dl[i:i + 8]) for i in range(0, n0, 8)]
    if len(sys.argv) > 4:
        sel = int(sys.argv[4])
        chunks = chunks[:sel]
        n0 = sum(len(c[0]) for c in chunks)
    tot = dict(evaluated=0, passed=0, split=0, failed=0, discarded=0, maxpass=0.0,
               minw_pass=1.0, negdef=0, fails=[], inball=0)
    with Pool(nproc) as p:
        for st in p.imap_unordered(work, chunks):
            for k in ('evaluated', 'passed', 'split', 'failed', 'discarded', 'negdef', 'inball'):
                tot[k] += st[k]
            tot['maxpass'] = max(tot['maxpass'], st['maxpass'])
            tot['minw_pass'] = min(tot['minw_pass'], st['minw_pass'])
            tot['fails'] += st['fails'][:5]
    tot['initial'] = n0
    tot['RSTAR'] = RSTAR
    tot['BALL_T'] = BALL_T
    tot['count_check'] = (tot['evaluated'] + tot['discarded'] + tot['inball'] - n0 == 2 * tot['split'])
    tot['passed_check'] = (tot['passed'] + tot['split'] + tot['failed'] == tot['evaluated'])
    tot['seconds'] = round(time.time() - t0, 1)
    tot['fails'] = tot['fails'][:20]
    print(json.dumps(tot, indent=1))


if __name__ == '__main__':
    main()
