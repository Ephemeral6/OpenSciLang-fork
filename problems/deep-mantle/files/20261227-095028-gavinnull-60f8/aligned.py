"""Controlled reruns on the target's inputs: mesh cut at the PREM layer tops of
the target (no 6291 km cut) plus 3480 + H km, H = (0, 50, ..., 891), and
M2 = 1.93227362 cycles/day.  Usage: python aligned.py 10,0.15625 [scaled]
Prints element counts, the full-load results of fullload.run, the endpoint-load
vertex ratios for both the one-component and the two-component end load, and,
with 'scaled', the free surface derivative from the diagonally equilibrated
solve next to the unscaled one (both with 3 refinement steps)."""
import math, sys
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
SCALED = 'scaled' in sys.argv[2:]
sys.argv[2:] = []                 # slipcheck reads argv[2] as G
import slipcheck as S
import fullload as FL

TOPS = [1221.5, 3480, 3630, 5600, 5701, 5771, 5971, 6151, 6346.6, 6356, 6371]
NAMES = ['ic', 'oc', 'dpp', 'lm', 'lm2', 'tz3', 'tz2', 'tz1', 'lid', 'c2', 'c1']
H = (0, 50, 100, 150, 191, 200, 250, 300, 350, 391, 500, 600, 667, 680, 700, 891)
cuts = sorted(set([0.0] + TOPS + [3480.0 + t for t in H]))
reg = []
for r0, r1 in zip(cuts[:-1], cuts[1:]):
    reg.append((r0, r1, NAMES[next(k for k, t in enumerate(TOPS) if r1 <= t)]))
S.REG[:] = reg
S.MTOP[:] = S.mass_upto()
S.OMEGA = 2 * math.pi * 1.93227362 / 86400 / S.WT


def counts(M):
    c = [0, 0, 0]
    for r0, r1, i in M['els']:
        c[0 if r1 * S.A <= 1221.5 + 1e-9 else 1 if r1 * S.A <= 3480 + 1e-9 else 2] += 1
    return c


def vertex_ratios(M, dx):
    nn, vmap, els = M['nn'], M['vmap'], M['els']
    top = max(e for e, (r0, r1, i) in enumerate(els) if S.REG[i][2] == 'oc')
    vv = [dx[nn + vmap[e, 2]] for e in range(top, top - 6, -1)]
    mid = [dx[nn + vmap[top, 1]] / vv[0], vv[1] / dx[nn + vmap[top, 1]]]
    return [vv[k + 1] / vv[k] for k in range(5)], mid


def endloads(M, x0):
    nn = M['nn']
    rn = np.zeros(nn)
    for e, (r0, r1, i) in enumerate(M['els']):
        rn[2 * e:2 * e + 3] = [r0, 0.5 * (r0 + r1), r1]
    ib = int(np.argmin(abs(rn - 3480 / S.A))); ic = int(np.argmin(abs(rn - 1221.5 / S.A)))
    b, c = rn[ib], rn[ic]
    cs, cf = M['special'][('ic', 'oc')]; bf, bs = M['special'][('oc', 'dpp')]
    cb = -1.5 * S.J * b * S.mat('oc', b)[0] * S.Qstatic(b)
    cc = -1.5 * S.J * c * S.mat('oc', c)[0] * S.Qstatic(c)
    F1 = np.zeros(M['N']); F1[nn + bf] = cb * x0[ib]; F1[nn + cf] = -cc * x0[ic]
    F2 = F1.copy(); F2[ib] += cb * x0[nn + bf]; F2[ic] -= cc * x0[nn + cf]
    return F1, F2


def scaled_free(M):
    nn, keep = M['nn'], M['keep']
    K = M['K'][keep][:, keep].tocsc()
    d = 1 / np.sqrt(abs(K.diagonal()))
    Ks = (sp.diags(d) @ K @ sp.diags(d)).tocsc(); lu = spl.splu(Ks)
    def sol(b):
        y = lu.solve(d * b)
        for _ in range(3):
            y = y + lu.solve(d * b - Ks @ y)
        return d * y
    x0 = np.zeros(M['N']); x0[keep] = sol(M['F'][keep])
    dx = np.zeros(M['N']); dx[keep] = sol(FL.load(M, x0)[keep])
    return dx[nn - 1]


if __name__ == '__main__':
    print('OMEGA', S.OMEGA, 'regions', len(S.REG))
    for h in [float(s) for s in sys.argv[1].split(',')]:
        M = S.build(h)
        print('---\nhmax', h, 'counts', counts(M), 'total', len(M['els']))
        x0 = S.solve(M, M['F'])
        F1, F2 = endloads(M, x0)
        for name, F in (('one-component', F1), ('two-component', F2)):
            vr, mid = vertex_ratios(M, S.solve(M, F))
            print('vertex_ratios', name, vr, 'mid/outer, inner/mid', mid)
        if SCALED:
            print('K_free_scaled', repr(scaled_free(M)))
        for k, v in FL.run(h).items():
            print(k, repr(v))
        sys.stdout.flush()
