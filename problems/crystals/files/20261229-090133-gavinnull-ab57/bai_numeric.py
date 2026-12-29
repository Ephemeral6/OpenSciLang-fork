"""Own numerical model of two-site crystals in Bai's plane coordinates (PC-90740 PROOF.md, f1cbecf).

Plane lattice P = Z u + Z v with |u|^2=a, |v|^2=b, |u-v|^2=c, m=(a+b-c)/2, area A.
Horizontal shifts are given in fractional coordinates (sigma1, sigma2): s = sigma1 u + sigma2 v.
Energies use V(r) = r^-12 - 2 r^-6, energy per atom, each pair once.

Plane sums of V at height z > 0 use the Poisson/Bessel form (derived independently):
  sum_y V(sqrt(|s+y|^2+z^2)) = (1/A) [ f0(z) + sum_{k in P*, k!=0} f_|k|(z) cos(2 pi k.s) ],
  f0 = pi/(5 z^10) - pi/z^4,  f_t = 2 pi [ (pi t/z)^5 K5(2 pi t z)/120 - (pi t/z)^2 K2(2 pi t z) ].
Zero modes of arithmetic families of layers are summed exactly with Hurwitz zeta.
"""
import numpy as np
from scipy.special import kve, zeta

PI = np.pi


class Plane:
    def __init__(self, a, b, c, K=12):
        self.a, self.b, self.c = a, b, c
        m = (a + b - c) / 2
        self.m = m
        self.A = np.sqrt(a * b - m * m)
        ii, jj = np.meshgrid(np.arange(-K, K + 1), np.arange(-K, K + 1), indexing='ij')
        ii, jj = ii.ravel(), jj.ravel()
        keep = (ii != 0) | (jj != 0)
        self.i, self.j = ii[keep].astype(float), jj[keep].astype(float)
        # |i u* + j v*|^2 with dual Gram = G^{-1}
        A2 = self.A ** 2
        self.t = np.sqrt((b * self.i ** 2 + a * self.j ** 2 - 2 * m * self.i * self.j) / A2)

    def ft(self, z):
        """nonzero-mode coefficients f_t(z) for all retained k (vector)."""
        t = self.t
        x = 2 * PI * t * z
        e = np.exp(-x)
        return 2 * PI * ((PI * t / z) ** 5 * kve(5, x) * e / 120 - (PI * t / z) ** 2 * kve(2, x) * e)

    def osc(self, s1, s2, z):
        """(1/A) * nonzero-mode part of the plane sum of V at shift (s1,s2), height z."""
        if z * self.t.min() * 2 * PI > 45:
            return 0.0
        return np.dot(self.ft(z), np.cos(2 * PI * (self.i * s1 + self.j * s2))) / self.A

    def plane_V(self, s1, s2, z):
        return (PI / (5 * z ** 10) - PI / z ** 4) / self.A + self.osc(s1, s2, z)

    def in_plane_V(self, N=60):
        """(1/2) sum_{y != 0} V(|y|) by direct summation plus an r^-6 tail estimate."""
        ii, jj = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing='ij')
        r2 = self.a * ii ** 2 + self.b * jj ** 2 + 2 * self.m * ii * jj
        R2 = (N - 1) ** 2 * 0.75 * self.a  # disc fully inside the index square
        sel = (r2 > 0) & (r2 <= R2)
        x = r2[sel]
        tail = -PI / (2 * self.A * R2 ** 2)  # (1/2) * int_{r>R} (-2 r^-6) 2 pi r dr / A
        return 0.5 * np.sum(x ** -6.0 - 2 * x ** -3.0) + tail


def hz(n, H, c):
    """sum_{k>=1} (k H + c)^-n."""
    return H ** (-n) * zeta(n, 1 + c / H)


def f0sum(H, c):
    return PI / 5 * hz(10, H, c) - PI * hz(4, H, c)


def energy_two_site(P, p, q, h, hp, with_near=True):
    """Energy per atom of the crystal with alternating steps (p,h),(q,h') on plane P.
    p, q fractional shifts. If with_near is False, omit the in-plane and first-layer terms
    (they cancel in the two-gap comparison)."""
    H2 = h + hp
    s = (p[0] + q[0], p[1] + q[1])
    A = P.A
    E = (f0sum(H2, 0.0) + 0.5 * (f0sum(H2, h) + f0sum(H2, hp))) / A
    k = 1
    while True:
        zmin = k * H2
        if zmin * P.t.min() * 2 * PI > 45 or k > 400:
            break
        E += P.osc(k * s[0], k * s[1], k * H2)
        E += 0.5 * (P.osc(k * s[0] + p[0], k * s[1] + p[1], k * H2 + h)
                    + P.osc(k * s[0] + q[0], k * s[1] + q[1], k * H2 + hp))
        k += 1
    if with_near:
        E += P.in_plane_V() + 0.5 * (P.plane_V(p[0], p[1], h) + P.plane_V(q[0], q[1], hp))
    return E


def energy_abab(P, p, h, with_near=True):
    return energy_two_site(P, p, (-p[0], -p[1]), h, h, with_near)


def two_gap_diff(P, p, q, h, hp):
    """A * [ E - (E_B(p,h) + E_B(q,h'))/2 ] (near terms cancel exactly)."""
    d = energy_two_site(P, p, q, h, hp, False) - 0.5 * (
        energy_abab(P, p, h, False) + energy_abab(P, q, hp, False))
    return P.A * d


def W(t, z):
    return PI ** 3 * (t / z) ** 2 * (t * z) ** -0.5 * np.exp(-2 * PI * t * z)


def two_gap_claimed_floor(P, p, q, h, hp):
    """(4 S + 69 D^2)/100 from the proof's final line of the two-gap comparison."""
    H = (h + hp) / 2
    D = (hp - h) / 2
    g1 = 2 * PI * (p[0] + q[0])  # k = u*: k.(p+q) = sigma1
    g2 = 2 * PI * (p[1] + q[1])
    t1 = np.sqrt(P.b) / P.A
    t2 = np.sqrt(P.a) / P.A
    S = W(t1, 2 * H) * (1 - np.cos(g1)) + W(t2, 2 * H) * (1 - np.cos(g2))
    return (4 * S + 69 * D * D) / 100


def direct_plane_V(P, s1, s2, z, N=400):
    """Direct real-space plane sum (control only)."""
    ii, jj = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing='ij')
    X1 = ii + s1
    X2 = jj + s2
    r2 = P.a * X1 ** 2 + P.b * X2 ** 2 + 2 * P.m * X1 * X2 + z * z
    R2 = (N - 2) ** 2 * 0.75 * P.a
    sel = r2 - z * z <= R2
    x = r2[sel]
    # tail of -2 r^-6 over rho > R: -(2/A) * 2 pi * int rho (rho^2+z^2)^-3 drho = -(pi/A) (R^2+z^2)^-2
    tail = -PI / P.A / (R2 + z * z) ** 2
    return np.sum(x ** -6.0 - 2 * x ** -3.0) + tail
