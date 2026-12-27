"""Evaluate the 13 distinct close-packed stackings (period <= 6) from stack.py; the 12 with N > 1 are BFGS-polished, FCC is not."""
import sys, json, numpy as np
sys.path.insert(0, '.')
sys.argv = ['x']
from ljsearch import *
import stack  # noqa: runs nothing with empty argv
from scipy.optimize import minimize
from multiprocessing import Pool
SEQS = ['-', '-+', '--+', '---+', '--++', '----+', '---++', '--+-+', '-----+', '----++', '---+-+', '---+++', '--+-++']
def work(lab):
    cs = np.array([1 if c == '+' else -1 for c in lab]); N = len(cs)
    L, s = stack.build(cs); L = to_lower(L)
    L, s, _ = relax(L, s, 3.0, True)
    A12, A6 = sums_smooth(L, s, 4, 9); L = L / (A12 / A6) ** (1 / 6)
    f = lambda p: best_scale_energy_smooth(*unpack(p, N), 10, 20)
    def jac(p, h=1e-6):
        g = np.zeros_like(p)
        for k in range(len(p)):
            d = np.zeros_like(p); d[k] = h
            g[k] = (f(p + d) - f(p - d)) / (2 * h)
        return g
    p = pack(L, s)
    if N > 1:
        p = minimize(f, p, jac=jac, method='BFGS', options={'gtol': 1e-9, 'maxiter': 300}).x
    else:
        p = p  # FCC: one atom, lattice from stacking construction already exact up to scale
    E = best_scale_energy_smooth(*unpack(p, N), 14, 28)
    return lab, E
if __name__ == '__main__':
    with Pool(13) as pool:
        for lab, E in pool.map(work, SEQS):
            nh = sum(lab[i] != lab[(i + 1) % len(lab)] for i in range(len(lab)))
            print('%-7s h=%d/%d  E(14,28) %.12f  minus HCP %+.4e' % (lab, nh, len(lab), E, E + 8.611070459371386))
