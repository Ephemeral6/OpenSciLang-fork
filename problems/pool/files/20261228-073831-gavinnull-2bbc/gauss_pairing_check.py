"""Exact-rational check of the Gauss residual in the Zhao & Liu (2015) scheme.

Photonics 2(2):459, eqs (8)-(14): Yee E/H on a staggered grid, density n and
nodal current j at cell corners updated by the central-difference scheme (11)
with fluxes taken at tau-1/2, edge currents J from (12)-(14).
Periodic 3-D grid, Fraction arithmetic, no floating point.
The momentum update is a linear rational surrogate (Drude term + pressure
gradient); only the density row of (11) enters the Gauss identity.
Usage: python gauss_pairing_check.py [steps]
"""
import sys
from fractions import Fraction as Fr
import random
import numpy as np

random.seed(20261228)
N = (4, 3, 5)                     # periodic grid size
dx, dy, dz = Fr(1), Fr(2, 3), Fr(3, 4)
dt, mu = Fr(1, 5), Fr(1)
a, gam, beta = Fr(3, 2), Fr(1, 7), Fr(2, 9)


def rnd():
    return np.array([[[Fr(random.randint(-9, 9), random.randint(1, 6))
                       for _ in range(N[2])] for _ in range(N[1])]
                     for _ in range(N[0])], dtype=object)


def R(f, s, ax):                  # f[i+s] along axis ax (periodic)
    return np.roll(f, -s, axis=ax)


def cd(jx, jy, jz):               # nodal central difference, density row of (11)
    return ((R(jx, 1, 0) - R(jx, -1, 0)) / (2 * dx) + (R(jy, 1, 1) - R(jy, -1, 1)) / (2 * dy)
            + (R(jz, 1, 2) - R(jz, -1, 2)) / (2 * dz))


def edge(jx, jy, jz):             # eqs (12)-(14): J(i+1/2) = (j(i) + j(i+1))/2
    return (jx + R(jx, 1, 0)) / 2, (jy + R(jy, 1, 1)) / 2, (jz + R(jz, 1, 2)) / 2


def node(Ex, Ey, Ez):             # eqs (8)-(10) style: average two edges to the node
    return (Ex + R(Ex, -1, 0)) / 2, (Ey + R(Ey, -1, 1)) / 2, (Ez + R(Ez, -1, 2)) / 2


def filt(jx, jy, jz):             # eqs (15)-(17): (j(i+1) + 2 j(i) + j(i-1))/4 = node(edge(j))
    return node(*edge(jx, jy, jz))


def divY(Ex, Ey, Ez):             # Yee divergence at node (i,j,k)
    return (Ex - R(Ex, -1, 0)) / dx + (Ey - R(Ey, -1, 1)) / dy + (Ez - R(Ez, -1, 2)) / dz


def curlE(Ex, Ey, Ez):            # at H locations (forward differences)
    return ((R(Ez, 1, 1) - Ez) / dy - (R(Ey, 1, 2) - Ey) / dz,
            (R(Ex, 1, 2) - Ex) / dz - (R(Ez, 1, 0) - Ez) / dx,
            (R(Ey, 1, 0) - Ey) / dx - (R(Ex, 1, 1) - Ex) / dy)


def curlH(Hx, Hy, Hz):            # at E locations (backward differences)
    return ((Hz - R(Hz, -1, 1)) / dy - (Hy - R(Hy, -1, 2)) / dz,
            (Hx - R(Hx, -1, 2)) / dz - (Hz - R(Hz, -1, 0)) / dx,
            (Hy - R(Hy, -1, 0)) / dx - (Hx - R(Hx, -1, 1)) / dy)


def run(steps, mode, eps):
    """mode: 'paired'      E and n both use the same nodal j;
             'filt_state'  j replaced by filt(j) after each update (both consumers see it);
             'filt_E'      E uses edge(filt(j)), density uses j;
             'filt_n'      density uses filt(j), E uses edge(j).
       eps: tuple of edge permittivity arrays (Ex, Ey, Ez locations)."""
    random.seed(7)
    E = [rnd() for _ in range(3)]; H = [rnd() for _ in range(3)]
    n = rnd(); j = [rnd() for _ in range(3)]
    jn = j                        # current seen by the density update
    out = []
    for t in range(steps):
        H = [h - dt / mu * c for h, c in zip(H, curlE(*E))]
        En = node(*E)
        n_new = n - dt * cd(*jn)                        # density row of (11), flux at tau-1/2
        pg = [(R(n, 1, ax) - R(n, -1, ax)) / (2 * d) for ax, d in zip(range(3), (dx, dy, dz))]
        j = [jc + dt * (a * e - gam * jc) - dt * beta * g for jc, e, g in zip(j, En, pg)]
        n = n_new
        if mode == 'filt_state':
            j = list(filt(*j))
        jE = list(filt(*j)) if mode == 'filt_E' else j
        jn = list(filt(*j)) if mode == 'filt_n' else j
        J = edge(*jE)
        E = [e + dt / ep * (c - Jc) for e, ep, c, Jc in zip(E, eps, curlH(*H), J)]
        # after this step: E at tau+1, n at tau+1/2; next density step uses jn at tau+1/2
        n_next = n - dt * cd(*jn)                        # n at tau+3/2 (not stored)
        wdiv = divY(*[ep * e for ep, e in zip(eps, E)])
        out.append(dict(cross=wdiv - n_next,            # eps*divE^{tau+1} - n^{tau+3/2}
                        same=wdiv - n,                  # eps*divE^{tau+1} - n^{tau+1/2}
                        plain=divY(*E) - n_next))       # unweighted divergence
    return out


def maxdev(seq, key):
    r0 = seq[0][key]
    return max(abs(x) for s in seq for x in (s[key] - r0).flat)


if __name__ == '__main__':
    steps = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    # identity: edge-averaged Yee divergence == nodal central difference
    random.seed(1)
    jj = [rnd() for _ in range(3)]
    print('identity divY(edge(j)) - cd(j): max |diff| =',
          max(abs(x) for x in (divY(*edge(*jj)) - cd(*jj)).flat))
    print('filter == node(edge(j)) == (j(i+1)+2j(i)+j(i-1))/4 (x):',
          all(x == 0 for x in (filt(*jj)[0] - (R(jj[0], 1, 0) + 2 * jj[0] + R(jj[0], -1, 0)) / 4).flat))
    print('identity divY(edge(filt j)) - cd(j): max |diff| =',
          max(abs(x) for x in (divY(*edge(*filt(*jj))) - cd(*jj)).flat))
    one = tuple(np.full(N, Fr(1), dtype=object) for _ in range(3))
    random.seed(3)
    choices = [Fr(1), Fr(19, 5), Fr(9, 4)]           # vacuum, ITO 3.8, glass 2.25
    diel = tuple(np.array([[[random.choice(choices) for _ in range(N[2])] for _ in range(N[1])]
                           for _ in range(N[0])], dtype=object) for _ in range(3))
    for mode in ('paired', 'filt_state', 'filt_E', 'filt_n'):
        s = run(steps, mode, one)
        print(f'vacuum {mode:10s} steps={steps}: max|cross residual drift| = {maxdev(s, "cross")}'
              f'  max|same-time residual drift| = {maxdev(s, "same")}')
    s = run(steps, 'paired', diel)
    print(f'dielectric paired steps={steps}: weighted cross drift = {maxdev(s, "cross")}'
          f'  unweighted cross drift = {maxdev(s, "plain")}')
