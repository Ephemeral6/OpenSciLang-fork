"""Null distribution of the pooled anisotropy ratio sum_c sth2_c / sum_c sz2_c when per-case scales differ.
Under H0 (common flat spectrum near 0 in both directions, Gaussian modes): sz2_c = s_c X_c/8, sth2_c = s_c Y_c/8,
X, Y ~ chi2_8 independent. s_c is taken as the combined (z 4 + theta 4) estimate of each case.
Usage: python -I pooled.py NPZ_DIR"""
import sys, os
import numpy as np
from scipy import stats
Lz, Lt = 15.0, 2 * np.pi
sz2, st2 = [], []
for c in 'BCDEFG':
    d = np.load(os.path.join(sys.argv[1], c + '.npz'))
    nth, nz = int(d['nth']), int(d['nz']); N = nth * nz
    Ub = d['row_s1'].sum() / N
    Q = d['row_s2'] / nth - 2 * Ub * d['row_s1'] / nth + Ub ** 2
    Qt = d['col_s2'] / nz - 2 * Ub * d['col_s1'] / nz + Ub ** 2
    Iz = np.abs(Lz / nz * np.fft.rfft(Q - Q.mean())) ** 2 / Lz
    It = np.abs(Lt / nth * np.fft.rfft(Qt - Qt.mean())) ** 2 / Lt
    sz2.append(Iz[1:5].mean() / Lz); st2.append(It[1:5].mean() / Lt)
sz2, st2 = np.array(sz2), np.array(st2)
R = st2.sum() / sz2.sum()
s = (sz2 + st2) / 2
rng = np.random.default_rng(2026)
n = 2000000
X = rng.chisquare(8, (n, 6)) / 8; Y = rng.chisquare(8, (n, 6)) / 8
Rs = (Y * s).sum(1) / (X * s).sum(1)
p1 = (Rs >= R).mean()
print('pooled ratio %.3f; F(48,48) two-sided p %.2e; MC (unequal scales) one-sided p %.2e, two-sided %.2e' %
      (R, 2 * stats.f.sf(R, 48, 48), p1, 2 * p1))
# Satterthwaite effective dof of the weighted sum
nu = 8 * s.sum() ** 2 / (s ** 2).sum()
print('Satterthwaite dof per direction %.1f (48 if scales equal); F(nu,nu) two-sided p %.2e' % (nu, 2 * stats.f.sf(R, nu, nu)))
# scale-free alternative: sum of log ratios, each log F(8,8)
L = np.log(st2 / sz2).sum()
Ls = np.log(rng.chisquare(8, (n, 6)) / rng.chisquare(8, (n, 6))).sum(1)
print('sum log ratios %.3f; MC two-sided p %.2e' % (L, 2 * (Ls >= L).mean()))
