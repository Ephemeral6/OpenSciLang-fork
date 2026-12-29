"""Column generation over the layer parameters (a, m, b, Y) of the
lj-weighted-centres lemma (floating point search only)."""
import sys, json, time, argparse
import numpy as np
import wcopt


def grid(mstep, astep, bstep, Ys, m0=9580, m1=9869):
    out = []
    for m in range(m0, m1 + 1, mstep):
        for a in range(9480, m, astep):
            for b in range(m + bstep, 9951, bstep):
                for Y in Ys:
                    out.append((a, m, b, Y))
    return np.array(out)


def price(cands, d, s):
    mu, th = wcopt.LAST['mu'], wcopt.LAST['theta']
    sel = (np.abs(mu) > 0) & ~np.isnan(th)
    th, mu = th[sel], mu[sel]
    r = s * np.tan(th / 2)
    keep = r <= 1.52
    th, mu = th[keep], mu[keep]
    rc = np.empty(len(cands))
    for i in range(0, len(cands), 4000):
        chunk = [tuple(x) for x in cands[i:i + 4000]]
        A, _ = wcopt.space_rows(th, d, s, chunk)
        rc[i:i + 4000] = 5 - mu @ A[:, d + 1:]
    return rc


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--d', type=int, default=96)
    ap.add_argument('--s', type=float, default=2.)
    ap.add_argument('--w2', action='store_true')
    ap.add_argument('--rounds', type=int, default=12)
    ap.add_argument('--add', type=int, default=40)
    ap.add_argument('--grid', default='10,10,10')
    ap.add_argument('--Ys', default='10100,10120,10140,10150,10160,10170')
    ap.add_argument('--start')
    ap.add_argument('--local')
    ap.add_argument('--pad', type=float, default=2e-9)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    wcopt.W2 = a.w2
    if a.start:
        pool = [tuple(r[:4]) for r in json.load(open(a.start))['layers']]
    else:
        pool = wcopt.pool()
    ms, as_, bs = map(int, a.grid.split(','))
    cands = grid(ms, as_, bs, [int(y) for y in a.Ys.split(',')])
    if a.local:
        st = int(a.local)
        near = {(x + i * st, m + j * st, y + k * st, Y + l * st) for x, m, y, Y in pool
                for i in range(-3, 4) for j in range(-3, 4) for k in range(-3, 4) for l in range(-3, 4)}
        cands = np.array(sorted(set(map(tuple, cands.tolist())) | near))
    print('candidates (before exact filter)', len(cands), flush=True)
    bad = set()
    best = None
    for rnd in range(a.rounds):
        t0 = time.time()
        out = wcopt.optimize(pool, a.d, a.s, pad=a.pad, verbose=False)
        if out is None:
            break
        fun, err, y = out
        nact = int((y[a.d + 1:] > 0).sum())
        if best is None or fun < best[0]:
            best = (fun, err, y, list(pool))
        rc = price(cands, a.d, a.s)
        order = np.argsort(rc)
        new = []
        for i in order:
            if rc[i] >= -1e-9 or len(new) >= a.add:
                break
            t = tuple(int(x) for x in cands[i])
            if t in bad or t in pool:
                continue
            if wcopt.allowed(*t):
                new.append(t)
            else:
                bad.add(t)
        print(f'round {rnd} pool {len(pool)} cost {fun:.10f} err {err:.1e} active {nact} '
              f'min rc {rc[order[0]]:.2e} added {len(new)} ({time.time()-t0:.0f}s)', flush=True)
        # keep active columns plus the new ones
        pool = [l for l, c in zip(pool, y[a.d + 1:]) if c > 0] + new
        if not new:
            break
    fun, err, y, lay = best
    act = [(l, float(c)) for l, c in zip(lay, y[a.d + 1:]) if c > 0]
    print(f'RESULT d {a.d} s {a.s} cost {fun:.10f} err {err:.2e} active {len(act)}', flush=True)
    print('active', act, flush=True)
    json.dump(wcopt.payload(y, a.d, a.s, lay), open(a.out, 'w'))
