"""Float64 Epstein zeta Z_s(G) = sum_{n != 0} (n^T G n)^(-s) for 3x3 Gram G, by the
Riemann (Ewald) splitting at t = 1 after normalising to unit covolume:
  pi^-s Gamma(s) Z_s = sum' G_s(pi q) + sum' G_{3/2-s}(pi q*) + 1/(s-3/2) - 1/s,
  G_a(x) = int_1^inf t^(a-1) e^(-xt) dt = x^-a Gamma(a, x)."""
import numpy as np
from scipy.special import gammaincc, gamma, erfc

import os
K = int(os.environ.get("EWALD_K", "6"))
_r = np.arange(-K, K + 1)
NN = np.array(np.meshgrid(_r, _r, _r, indexing="ij")).reshape(3, -1).T
NN = NN[np.any(NN != 0, axis=1)].astype(float)

def Gup(a, x):
    """Upper incomplete gamma Gamma(a,x) for a in {k, k+1/2, -k-1/2}."""
    if a > 0:
        return gammaincc(a, x) * gamma(a)
    # downward recurrence from a+1:  Gamma(a,x) = (Gamma(a+1,x) - x^a e^-x)/a
    return (Gup(a + 1, x) - x**a * np.exp(-x)) / a

def Ga(a, x):
    return x ** (-a) * Gup(a, x)

def Z(G, s):
    det = np.linalg.det(G)
    al = det ** (-1 / 3)
    Gp = al * G  # unit covolume
    q = np.einsum("ni,ij,nj->n", NN, Gp, NN)
    qs = np.einsum("ni,ij,nj->n", NN, np.linalg.inv(Gp), NN)
    val = Ga(s, np.pi * q).sum() + Ga(1.5 - s, np.pi * qs).sum() + 1 / (s - 1.5) - 1 / s
    return al**s * val * np.pi**s / gamma(s)

def gram(x):
    b, c, d, e, f = x
    return np.array([[1, f, e], [f, b, d], [e, d, c]], float)

def unitcov(G):
    return G / np.linalg.det(G) ** (1 / 3)

GF = unitcov(gram((1, 1, .5, .5, .5)))  # FCC, unit covolume

def Fratio(G):
    return Z(G, 3) ** 2 / Z(G, 6)

def energy(G, V):
    """LJ energy per atom (1/2) sum V(|p|) for the lattice of shape G scaled to covolume V."""
    Gu = unitcov(G) * V ** (2 / 3)
    return 0.5 * Z(Gu, 6) - Z(Gu, 3)

def LX(X):
    """Gram of Luo-Wei body-centred tetragonal family L_X = (4X)^(-1/6) diag(sqrt X,1,1) D3,
    with D3 basis (1,1,0),(1,-1,0),(0,1,1)."""
    B = np.array([[1, 1, 0], [1, -1, 0], [0, 1, 1]], float).T  # columns = basis
    M = np.diag([np.sqrt(X), 1, 1]) @ B
    G = M.T @ M
    return unitcov(G)

def HY(Y):
    """Gram of simple hexagonal H_Y: triangular layer (1,0,0),(1/2,sqrt3/2,0) and (0,0,sqrt Y)."""
    G = np.array([[1, .5, 0], [.5, 1, 0], [0, 0, Y]], float)
    return unitcov(G)
