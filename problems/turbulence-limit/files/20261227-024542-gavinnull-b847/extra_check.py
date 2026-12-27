"""Extra checks on shell_check.py outputs.  usage: python -I extra_check.py OUTDIR"""
import sys
import numpy as np
from scipy import stats
D = sys.argv[1]; MM, NN = 16, 32
def ix(m, n):
    return (m if m >= 0 else 2 * MM + 1 + m, n if n >= 0 else 2 * NN + 1 + n)
def p2(s, k):
    c = stats.chi2.cdf(s, k); return 2 * min(c, 1 - c)
for c in 'BCDEF':
    z = np.load(f'{D}/{c}_main.npz'); M, G = z['M'], z['G']
    out = []
    for K in (8, 16):
        r = np.array([M[ix(m, 0)] / G[ix(m, 0)] for m in range(1, K + 1)])
        rm = sum(M[ix(m, 0)] for m in range(1, K + 1)) / sum(G[ix(m, 0)] for m in range(1, K + 1))
        out.append(f'z m=1..{K}: mean ratio {r.mean():.2f} (p {p2(2*r.sum(), 2*K):.2g}), ratio-of-means {rm:.2f} (p {p2(2*K*rm, 2*K):.2g})')
    ra = [M[ix(0, n)] / G[ix(0, n)] for n in range(1, 5)]
    print(c, '|', ' | '.join(out), '| az per-mode M/G n=1..4', np.round(ra, 2))
    s = np.load(f'{D}/{c}_sur.npz'); Ms, Gs = s['M'], s['G']
    def rom(MA, GA, S):
        return np.array([MA[..., ix(m, n)[0], ix(m, n)[1]] for m, n in S]).mean(0) / np.array([GA[..., ix(m, n)[0], ix(m, n)[1]] for m, n in S]).mean(0)
    A4 = [(0, n) for n in range(1, 5)]; Z4 = [(m, 0) for m in range(1, 5)]
    for nm, S in (('az', A4), ('z', Z4)):
        meas = rom(M, G, S); sur = rom(Ms, Gs, S)
        print(f'   surrogates {nm}: measured {meas:.2f}, surrogates >= measured: {int((sur >= meas).sum())}/{len(sur)}, surrogate max {sur.max():.2f}')
