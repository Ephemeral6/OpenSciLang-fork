"""Numerical trend of the proved two-point ceilings E(R) (not a proof): fit E(R) = L_inf + a R^-p.
Values: R = 14 (0b4d), 20, 24, 28, 36 (13c8), 36' (lj-r36-fft-check), 48, 60, 72 (this record, scaled ceilings).
usage: python fit.py
"""
import numpy as np
from scipy.optimize import curve_fit

data = {14: -9.089759667932, 20: -9.109895511586, 24: -9.115959689406, 28: -9.119822623804,
        36: -9.124146198961}
import json, os
here = os.path.dirname(os.path.abspath(__file__))
data.update({int(k): v for k, v in json.load(open(os.path.join(here, 'ceilings.json'))).items()})
R = np.array(sorted(data), float); E = np.array([data[int(r)] for r in R])
print('R  :', ' '.join(f'{int(r):>14d}' for r in R))
print('E  :', ' '.join(f'{e:14.9f}' for e in E))
for lo in (14, 24):
    m = R >= lo
    for p in (1.5, 2.0, 2.5):
        A = np.vstack([np.ones(m.sum()), R[m]**-p]).T
        (L, a), res, *_ = np.linalg.lstsq(A, E[m], rcond=None)
        rms = np.sqrt(np.mean((A @ [L, a] - E[m])**2))
        print(f'R >= {lo:2d}, p = {p}: L_inf = {L:.5f}, a = {a:.3f}, rms residual {rms:.1e}')
    f = lambda r, L, a, p: L + a*r**-p
    (L, a, p), cov = curve_fit(f, R[m], E[m], p0=(-9.13, 5, 1.8))
    sL, sa, sp = np.sqrt(np.diag(cov))
    print(f'R >= {lo:2d}, free p: L_inf = {L:.5f} +- {sL:.5f}, a = {a:.3f}, p = {p:.3f} +- {sp:.3f}')
