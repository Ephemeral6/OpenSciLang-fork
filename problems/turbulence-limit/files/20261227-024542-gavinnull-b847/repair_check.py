"""Repair-round checks on reduced/*_main.npz.  usage: python -I repair_check.py REDUCED_DIR
(1) diagonal term in the fixed-amplitude surrogate expectation: E[M(k)] = G(k) - sum_{2q=k} P_q^2
(2) full decomposition of M over the 4-mode subsets: beta^2 P + |r|^2 + cross."""
import sys
import numpy as np
D = sys.argv[1]; MM, NN = 16, 32
def ix(m, n):
    return (m if m >= 0 else 2 * MM + 1 + m, n if n >= 0 else 2 * NN + 1 + n)
FIT = [(m, 0) for m in range(1, 9)] + [(m, n) for n in range(1, 5) for m in range(-8, 9)]
A4 = [(0, n) for n in range(1, 5)]; Z4 = [(m, 0) for m in range(1, 5)]
for c in 'BCDEF':
    z = np.load(f'{D}/{c}_main.npz'); M, G, uh, Qh, top = z['M'], z['G'], z['uh'], z['Qh'], z['top']
    P = np.abs(uh) ** 2
    a = np.array([uh[ix(*k)] for k in FIT]); b = np.array([Qh[ix(*k)] for k in FIT])
    beta = ((np.conj(a) * b).sum() / (np.abs(a) ** 2).sum()).real
    pmin = top[:, 2].min()   # smallest retained full-plane P^2: bound for unretained diagonal terms
    line = [c]
    for nm, S in (('az', A4), ('z', Z4)):
        g = np.array([G[ix(*k)] for k in S]); mm = np.array([M[ix(*k)] for k in S])
        diag = np.array([P[ix(k[0] // 2, k[1] // 2)] ** 2 if (k[0] % 2 == 0 and k[1] % 2 == 0) else 0.0 for k in S])
        nd = np.array([3 if (k[0] % 2 == 0 and k[1] % 2 == 0) else 0 for k in S])   # 3 aliased solutions outside window
        e_lo = 1 - (diag.sum() + (nd * pmin).sum()) / g.sum(); e_hi = 1 - diag.sum() / g.sum()
        u = np.array([uh[ix(*k)] for k in S]); q = np.array([Qh[ix(*k)] for k in S]); r = q - beta * u
        coh = beta ** 2 * (np.abs(u) ** 2).sum() / g.sum(); res = (np.abs(r) ** 2).sum() / g.sum()
        cross = 2 * (beta * u * np.conj(r)).real.sum() / g.sum()
        line.append(f'{nm}: per-mode diag/G (window only) {np.round(diag / g, 4)}')
        line.append(f'{nm}: E[sur sumM/sumG] in [{e_lo:.3f},{e_hi:.3f}] | sumM/sumG {mm.sum()/g.sum():.3f} = coh {coh:.3f} + resid {res:.3f} + cross {cross:+.3f}'
                    f' | mean(M/G) {np.mean(mm/g):.3f} -> mean(|r|^2/G) {np.mean(np.abs(r)**2/g):.3f}')
    print(f'{c} beta {beta:.4f} (smallest retained top P^2 {pmin:.3g})'); [print('   ' + s) for s in line[1:]]
