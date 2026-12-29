"""Numerical (float64 Ewald) thresholds: V_FT and V_TH by root finding on the
family minima, and the FCC shape-Hessian ratio min v^T H6 v / v^T H3 v (limit of the
ratio in Luo-Wei (1.9) as L -> F)."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigh
from ewald import Z, GF, LX, HY, energy, gram, unitcov

def mX(V):
    r = minimize_scalar(lambda x: energy(LX(x), V), bounds=(0.2, 0.4), method="bounded", options=dict(xatol=1e-12))
    return r.fun, r.x
def mY(V):
    r = minimize_scalar(lambda y: energy(HY(y), V), bounds=(0.9, 2.5), method="bounded", options=dict(xatol=1e-12))
    return r.fun, r.x

vft = brentq(lambda V: mX(V)[0] - energy(GF, V), 1.05, 1.07, xtol=1e-14)
vth = brentq(lambda V: mY(V)[0] - mX(V)[0], 1.07, 1.08, xtol=1e-14)
print("V_FT = %.12f  X = %.8f   (Luo-Wei 1.0648235668)" % (vft, mX(vft)[1]))
print("V_TH = %.12f  X = %.8f  Y = %.8f   (Luo-Wei 1.0759906200)" % (vth, mX(vth)[1], mY(vth)[1]))
print("2 V_FT^2 = %.10f" % (2 * vft**2))

x0 = np.array([1, 1, .5, .5, .5]); h = 2e-3
def zs(x, s):
    return Z(unitcov(gram(x)), s)
H = {}
for s in (3, 6):
    M = np.zeros((5, 5))
    for i in range(5):
        for j in range(5):
            ei = np.eye(5)[i] * h; ej = np.eye(5)[j] * h
            M[i, j] = (zs(x0 + ei + ej, s) - zs(x0 + ei - ej, s) - zs(x0 - ei + ej, s) + zs(x0 - ei - ej, s)) / (4 * h * h)
    H[s] = M
print("eig H3:", np.round(np.linalg.eigvalsh(H[3]), 5), " (0 = covolume-preserving? should be >= 0)")
w = eigh(H[6], H[3] + 1e-12 * np.eye(5), eigvals_only=True)
print("generalized eigenvalues H6 v = mu H3 v:", np.round(w, 6))
print("FCC-limit ratio min mu = %.8f  vs 2 V_FT^2 = %.8f" % (w.min(), 2 * vft**2))
