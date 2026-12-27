import sys; sys.path.insert(0, '.')
import numpy as np
from ljsearch import *
from scipy.optimize import minimize_scalar
Lf = to_lower(np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]) * np.sqrt(2))
def hcp(ca):
    return np.array([[1, 0, 0], [.5, np.sqrt(3) / 2, 0], [0, 0, ca]]), np.array([[0, 0, 0], [1 / 3, 1 / 3, .5]])
for R in ((10, 20), (12, 24), (14, 28)):
    r = minimize_scalar(lambda ca: best_scale_energy_smooth(*hcp(ca), *R), bounds=(1.632, 1.634), method='bounded', options={'xatol': 1e-10})
    print(R, 'FCC %.12f' % best_scale_energy_smooth(Lf, np.zeros((1, 3)), *R), 'HCP opt c/a %.9f E %.12f' % (r.x, r.fun), flush=True)
