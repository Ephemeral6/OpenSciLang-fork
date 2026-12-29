"""Numerical (float64) reproduction of Luo-Wei numbers: FCC values, m(21/20),
thresholds V_FT, V_TH from (1.7)-(1.8)."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar, fsolve
from ewald import Z, GF, LX, HY, energy, Fratio, gram, NN

# validate Ewald against direct sums with a large cube for a generic lattice
G = gram((1.3, 1.7, .2, .3, .1))
r = np.arange(-40, 41); N = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
N = N[np.any(N != 0, 1)].astype(float)
q = np.einsum("ni,ij,nj->n", N, G, N)
print("check Z6 ewald vs direct:", Z(G, 6), (q**-6).sum())
print("check Z3 ewald vs direct(K=40, tail ~1e-4):", Z(G, 3), (q**-3).sum())

Z3F, Z6F = Z(GF, 3), Z(GF, 6)
print("unit-covolume FCC: E(F,3) =", repr(Z3F), " E(F,6) =", repr(Z6F))
print("free-scale FCC energy -E3^2/(2E6) =", repr(-Z3F**2 / (2 * Z6F)), " V* =", np.sqrt(Z6F / Z3F))
print("FCC energy at V=21/20:", repr(energy(GF, 21 / 20)), " (Luo-Wei Thm 4.11: -5.307450250293709021115)")

def phi(G, v):  # E(L,6) - 2 v^2 E(L,3) for unit covolume G
    return Z(G, 6) - 2 * v * v * Z(G, 3)

def dX(x, v, h=1e-5):
    return (phi(LX(x + h), v) - phi(LX(x - h), v)) / (2 * h)

def dY(y, v, h=1e-5):
    return (phi(HY(y + h), v) - phi(HY(y - h), v)) / (2 * h)

def eqFT(p):
    v, x = p
    return [dX(x, v), phi(LX(x), v) - phi(GF, v)]

vft, xft = fsolve(eqFT, [1.065, 0.27], xtol=1e-13)
print("V_FT =", repr(vft), " X =", repr(xft), " (Luo-Wei: 1.0648235668...)")

# V_TH: see check_thresholds.py (root finding on the family minima)

for V in [1.0, 21 / 20, 1.06, 1.07, 1.08, 1.1]:
    eF = energy(GF, V)
    rx = minimize_scalar(lambda x: energy(LX(x), V), bounds=(0.15, 0.6), method="bounded", options=dict(xatol=1e-10))
    ry = minimize_scalar(lambda y: energy(HY(y), V), bounds=(0.5, 5), method="bounded", options=dict(xatol=1e-10))
    print("V=%.4f  E_FCC=%.12f  min_X E(LX)=%.12f (X=%.6f)  min_Y E(HY)=%.12f (Y=%.6f)" % (V, eF, rx.fun, rx.x, ry.fun, ry.x))
