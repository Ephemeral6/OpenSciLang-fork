"""Independent LSWT check: sublattice magnetization of the S=1/2 J1-J2 square-lattice
Heisenberg model about the (pi,pi) Neel state, and the g where it vanishes.

Holstein-Primakoff, two-sublattice (rotated-frame) LSWT, energies in units of 4*J1*S:
  A_k = 1 - g*(1 - cos kx cos ky),  B_k = (cos kx + cos ky)/2,  w_k = sqrt(A_k^2 - B_k^2)
  dm = <a^dag a> = (1/2) * ( <A_k/w_k>_BZ - 1 ),   m(g) = S - dm,  S = 1/2.
Methods:
  1) Duffy transform of the triangle with the singular vertex (0,0), Gauss-Legendre tensor rule
     (the k -> (pi,pi)-k symmetry maps the other half onto it);
  2) shifted midpoint sum on an L x L grid of the full Brillouin zone (no k with w=0 hit),
     extrapolated in 1/L (leading correction ~1/L from the 1/|k| singularity);
  3) scipy.integrate.dblquad (adaptive) over the same Duffy unit square.
"""
import sys
import numpy as np
from scipy.integrate import dblquad
from scipy.optimize import brentq

S = 0.5


def f(kx, ky, g):
    A = 1.0 - g * (1.0 - np.cos(kx) * np.cos(ky))
    B = 0.5 * (np.cos(kx) + np.cos(ky))
    return A / np.sqrt(A * A - B * B)


def mean_duffy_gl(g, n):
    x, w = np.polynomial.legendre.leggauss(n)
    u = 0.5 * (x + 1.0); wu = 0.5 * w
    U, V = np.meshgrid(u, u, indexing="ij")
    W = np.outer(wu, wu)
    kx = np.pi * U * (1.0 - V)
    ky = np.pi * U * V
    return 2.0 * np.sum(W * U * f(kx, ky, g))


def mean_duffy_dblquad(g):
    val, err = dblquad(lambda v, u: u * f(np.pi * u * (1 - v), np.pi * u * v, g),
                       0.0, 1.0, 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
    return 2.0 * val


def mean_grid(g, L):
    k = (np.arange(L) + 0.5) * 2.0 * np.pi / L - np.pi
    KX, KY = np.meshgrid(k, k, indexing="ij")
    return np.mean(f(KX, KY, g))


def mean_grid_extrap(g, Ls=(1000, 2000, 4000)):
    # fit mean(L) = c0 + c1/L + c2/L^2
    vals = [mean_grid(g, L) for L in Ls]
    M = np.array([[1.0, 1.0 / L, 1.0 / L**2] for L in Ls])
    return np.linalg.solve(M, vals)[0]


def m_of(meanf):
    return S - 0.5 * (meanf - 1.0)


if __name__ == "__main__":
    print("convergence of method 1 (Duffy+GL) at g=0 and g=0.3779:")
    for g in (0.0, 0.3779):
        for n in (20, 40, 80, 160, 320):
            print(f"  g={g} n={n:4d}  m={m_of(mean_duffy_gl(g, n)):.12f}")
    print("m(g) table, three methods:")
    for g in (0.0, 0.1, 0.2, 0.3, 0.35, 0.37, 0.38, 0.4):
        m1 = m_of(mean_duffy_gl(g, 320))
        m2 = m_of(mean_grid_extrap(g))
        m3 = m_of(mean_duffy_dblquad(g))
        print(f"  g={g:.3f}  GL={m1:.10f}  grid={m2:.10f}  dblquad={m3:.10f}")
    gc1 = brentq(lambda g: m_of(mean_duffy_gl(g, 320)), 0.3, 0.45, xtol=1e-14)
    gc2 = brentq(lambda g: m_of(mean_grid_extrap(g)), 0.3, 0.45, xtol=1e-12)
    gc3 = brentq(lambda g: m_of(mean_duffy_dblquad(g)), 0.3, 0.45, xtol=1e-12)
    print(f"g_c (Duffy+GL n=320) = {gc1:.10f}")
    print(f"g_c (grid extrap)    = {gc2:.10f}")
    print(f"g_c (dblquad)        = {gc3:.10f}")
    # slope dm/dg at g_c
    h = 1e-5
    print("dm/dg at g_c =", (m_of(mean_duffy_gl(gc1 + h, 320)) - m_of(mean_duffy_gl(gc1 - h, 320))) / (2 * h))
    sys.stdout.flush()
