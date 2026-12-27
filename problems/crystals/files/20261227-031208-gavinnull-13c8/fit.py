"""Numerical trend of the proved ceilings (not a proof): fit E(R) = L_inf + a R^-p."""
import numpy as np
from scipy.optimize import curve_fit
R = np.array([20, 24, 28, 36.]); E = np.array([-9.109895511586, -9.115959689406, -9.119822623804, -9.124145925245])
for p in (1.5, 2.0, 2.5):
    A = np.vstack([np.ones(len(R)), R**-p]).T; c = np.linalg.lstsq(A, E, rcond=None)[0]
    print(f'p = {p}: L_inf = {c[0]:.5f}, a = {c[1]:.3f}, rms residual {np.sqrt(np.mean((A @ c - E)**2)):.1e}')
c, cov = curve_fit(lambda R, L, a, p: L + a*R**-p, R, E, p0=(-9.13, 8, 2))
print(f'free p: L_inf = {c[0]:.5f} +- {np.sqrt(cov[0,0]):.5f}, a = {c[1]:.3f}, p = {c[2]:.3f} +- {np.sqrt(cov[2,2]):.3f}')