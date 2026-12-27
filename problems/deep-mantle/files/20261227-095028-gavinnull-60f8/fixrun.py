"""Solid-trace replacement of the fluid-side end terms (interface-work variant)."""
import math, sys
import numpy as np
import slipcheck as S
import fullload as FL

A = S.A


def ends(M, x0, solid):
    nn = M['nn']; els = M['els']
    rn = np.zeros(nn)
    for e, (r0, r1, i) in enumerate(els):
        rn[2 * e:2 * e + 3] = [r0, 0.5 * (r0 + r1), r1]
    ib = int(np.argmin(abs(rn - 3480 / A))); ic = int(np.argmin(abs(rn - 1221.5 / A)))
    b, c = rn[ib], rn[ic]
    cs, cf = M['special'][('ic', 'oc')]; bf, bs = M['special'][('oc', 'dpp')]
    vb = nn + (bs if solid else bf); vc = nn + (cs if solid else cf)
    cb = -1.5 * S.J * b * S.mat('oc', b)[0] * S.Qstatic(b)
    cc = -1.5 * S.J * c * S.mat('oc', c)[0] * S.Qstatic(c)
    F = np.zeros(M['N'])
    F[vb] += cb * x0[ib]; F[ib] += cb * x0[vb]
    F[vc] -= cc * x0[ic]; F[ic] -= cc * x0[vc]
    return F


def fixed_load(M, x0):
    return FL.load(M, x0) - ends(M, x0, False) + ends(M, x0, True)


for h in [float(s) for s in sys.argv[1].split(',')]:
    M = S.build(h); nn = M['nn']
    x0 = S.solve(M, M['F'])
    dx = S.solve(M, fixed_load(M, x0))
    hd, l2 = FL.hdiv(M, dx)
    out = dict(hmax=h, K_solidtrace_free=dx[nn - 1], Hdiv_solidtrace_free=hd)
    ks = []
    for xi in (0.0, 1.0):
        T = S.constraint(M, xi)
        x0x = S.solve(M, M['F'], T)
        ks.append(S.solve(M, fixed_load(M, x0x), T)[nn - 1])
    out['K_solidtrace_xi0'] = ks[0]; out['K_solidtrace_xi1'] = ks[1]; out['diff_xi0_minus_xi1'] = ks[0] - ks[1]
    print('---')
    for k, v in out.items():
        print(k, repr(v))
    sys.stdout.flush()
