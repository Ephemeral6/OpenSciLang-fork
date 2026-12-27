"""Positive control for the necessary condition |v2 - v1| < Dmax (zero measurement error).

Draw random bound Newtonian pairs (r |V|^2 < 2 G* lam M), observe RVs and proper motions,
and check that the RV difference never reaches Dmax = T + sqrt(2 G* lam M / s)/C.
usage: python -I mc.py [N] [seed]
"""
import sys
import numpy as np

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 20261226)
GS = 132712440018e9 / (149597870700 * 1e6)
A = 648000000 / np.pi
K = 149597870700 / 31557600000
lam = 1.1

def rand_unit(n):
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1)[:, None]

d1 = A / rng.uniform(2, 20, N)                       # au, parallax 2..20 mas
sep = 10 ** rng.uniform(np.log10(250), np.log10(20000), N)
Rhat = rand_unit(N)
n1 = rand_unit(N)
x1 = d1[:, None] * n1
x2 = x1 + sep[:, None] * Rhat
d2 = np.linalg.norm(x2, axis=1)
n2 = x2 / d2[:, None]
M = rng.uniform(0.2, 3, N)
r = sep
vmax = np.sqrt(2 * GS * lam * M / r)
# half the cases: velocity along the bisector (worst case for the z-component)
Vhat = rand_unit(N)
ez = (n1 + n2) / np.linalg.norm(n1 + n2, axis=1)[:, None]
half = rng.random(N) < 0.5
Vhat[half] = ez[half] * np.sign(rng.normal(size=half.sum()))[:, None]
V = Vhat * (vmax * rng.uniform(0.9, 0.999999, N))[:, None]
Vcm = rng.normal(scale=40, size=(N, 3))
q = rng.uniform(0, 1, N)[:, None]
V1, V2 = Vcm - q * V, Vcm + (1 - q) * V
v1, v2 = (V1 * n1).sum(1), (V2 * n2).sum(1)
tau1 = V1 - v1[:, None] * n1
tau2 = V2 - v2[:, None] * n2
S = np.linalg.norm(n2 - n1, axis=1) / 2
C = np.sqrt(1 - S * S)
s = S * (d1 + d2)
T = S / C * (np.linalg.norm(tau1, axis=1) + np.linalg.norm(tau2, axis=1))
Dmax = T + np.sqrt(2 * GS * lam * M / s) / C
ratio = np.abs(v2 - v1) / Dmax
print('N', N, 'max |dv|/Dmax', ratio.max(), 'violations', int((ratio >= 1).sum()))
# negative control: drop the perspective term T -> violations expected for wide/fast-moving pairs
ratio0 = np.abs(v2 - v1) / (np.sqrt(2 * GS * lam * M / s) / C)
print('control without T: violations', int((ratio0 >= 1).sum()))
