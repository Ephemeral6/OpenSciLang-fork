"""Shifted HCP (numeric): E(c;d) = sum_x V(|x|+c) over HCP with shape g and nearest-neighbour distance d,
summed to radius Rc plus continuum tail. Also the scale-derivative sums at the optimal HCP.
usage: python shift.py g e_hcp
"""
import math, sys
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.integrate import quad
from relax import hcp_points

g = float(sys.argv[1]); e_hcp = float(sys.argv[2])
nn_unit = min(1.0, math.sqrt(1 / 3 + g * g))
Rc = 60.0
P = hcp_points(Rc, 1.0 / nn_unit, g / nn_unit)          # nn = 1
r = np.linalg.norm(P, axis=1); r = np.sort(r[r <= Rc])
rho1 = 2 / (math.sqrt(3) * (1 / nn_unit) ** 3 * g)        # density at nn = 1
V = lambda x: x ** -12 - 2 * x ** -6
dV = lambda x: -12 * x ** -13 + 12 * x ** -7


def E(c, d):
    s = float(np.sum(V(d * r + c)))
    R = d * Rc; rho = rho1 / d ** 3
    t = quad(lambda x: 4 * math.pi * rho * x * x * V(x + c), R, np.inf, epsabs=1e-14)[0]
    return s + t


# scale optimum check: d_HCP = nn at optimal scale
ds = minimize_scalar(lambda d: E(0, d), bounds=(0.95, 0.99), method="bounded", options={"xatol": 1e-11}).x
print(f"d_HCP={ds:.9f}  2e(1)={E(0, ds):.9f}  (2*e_hcp={2*e_hcp:.9f})")
x = ds * r
print(f"sum V'(|x|) (to Rc, no tail) = {np.sum(dV(x)):.5f} ; sum |x|V'(|x|) (to Rc) = {np.sum(x * dV(x)):.3e}")
cs = minimize_scalar(lambda c: E(c, ds), bounds=(0, 0.05), method="bounded", options={"xatol": 1e-10}).x
print(f"at d_HCP: optimal c={cs:.6f}  E={E(cs, ds):.6f}")
m = lambda d: minimize_scalar(lambda c: E(c, d), bounds=(0, 0.05), method="bounded", options={"xatol": 1e-11}).fun - 2 * e_hcp
dx = brentq(m, 0.972, 0.99, xtol=1e-10)
print(f"shifted HCP beats 2e_HCP iff d < {dx:.7f}")
