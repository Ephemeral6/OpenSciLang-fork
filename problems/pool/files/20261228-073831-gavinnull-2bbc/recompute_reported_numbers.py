"""Independent recomputation of the seed-dependent numbers and constants reported
in legacy-5a0c37c5e919 (2-D TE, periodic 6x6, eps0 = mu0 = dx = 1, dt = 1/2).
Only the input protocol is taken from the record (random.Random(20151) for T1/T2,
random.Random(7) for T3, value = Fraction(randint(-9, 9), randint(1, 7)), row-major
draw order); the update, divergence and drift code below is written separately
(numpy object arrays, np.roll). The record's script was not run.
"""
import math
import random
from fractions import Fraction as Fr
import numpy as np

N = 6
dt = Fr(1, 2)


def grid(rng):
    return np.array([[Fr(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(N)]
                     for _ in range(N)], dtype=object)


def B(f, ax):                     # f[i-1] along ax
    return np.roll(f, 1, axis=ax)


def F(f, ax):                     # f[i+1] along ax
    return np.roll(f, -1, axis=ax)


def div(Ex, Ey):                  # node divergence, backward differences
    return (Ex - B(Ex, 0)) + (Ey - B(Ey, 1))


def yee(Ex, Ey, Hz, ex, ey, Jx, Jy):
    Hz = Hz - dt * ((F(Ey, 0) - Ey) - (F(Ex, 1) - Ex))
    Ex = Ex + dt / ex * ((Hz - B(Hz, 1)) - Jx)
    Ey = Ey + dt / ey * (-(Hz - B(Hz, 0)) - Jy)
    return Ex, Ey, Hz


def Dc(jx, jy):                   # nodal central difference, dx = 1
    return (F(jx, 0) - B(jx, 0)) / 2 + (F(jy, 1) - B(jy, 1)) / 2


def S(jx, jy):                    # (1,2,1)/4 filter, eqs (15)-(16)
    return (F(jx, 0) + 2 * jx + B(jx, 0)) / 4, (F(jy, 1) + 2 * jy + B(jy, 1)) / 4


def mx(a):
    return max(abs(x) for x in a.flat)


one = np.full((N, N), Fr(1), dtype=object)
zero = np.full((N, N), Fr(0), dtype=object)
rng = random.Random(20151)
Ex, Ey, Hz = grid(rng), grid(rng), grid(rng)
d0 = div(Ex, Ey)
for _ in range(40):
    Ex, Ey, Hz = yee(Ex, Ey, Hz, one, one, zero, zero)
print('T1 max|divE(0)| =', mx(d0), ' max|divE(40)-divE(0)| =', mx(div(Ex, Ey) - d0))

col = [Fr(1), Fr(1), Fr(19, 5), Fr(9, 4), Fr(9, 4), Fr(1)]
ex = np.array([[(col[i] + col[(i + 1) % N]) / 2] * N for i in range(N)], dtype=object)
ey = np.array([[col[i]] * N for i in range(N)], dtype=object)
Ex, Ey, Hz = grid(rng), grid(rng), grid(rng)   # same rng continues after T1
w0, p0 = div(ex * Ex, ey * Ey), div(Ex, Ey)
for _ in range(40):
    Ex, Ey, Hz = yee(Ex, Ey, Hz, ex, ey, zero, zero)
print('T2 weighted drift =', mx(div(ex * Ex, ey * Ey) - w0),
      ' plain drift =', float(mx(div(Ex, Ey) - p0)))

for variant in ('A', 'B'):
    r = random.Random(7)
    Ex, Ey, Hz, n = grid(r), grid(r), grid(r), grid(r)
    R0 = div(Ex, Ey) - n
    acc = zero.copy()             # closed-form drift: sum dt*Dc(f - j)
    worst, wstep, wacc = Fr(0), 0, Fr(0)
    for s in range(1, 31):
        jx, jy = grid(r), grid(r)
        Jx, Jy = (jx + F(jx, 0)) / 2, (jy + F(jy, 1)) / 2
        Ex, Ey, Hz = yee(Ex, Ey, Hz, one, one, Jx, Jy)
        fx, fy = (jx, jy) if variant == 'A' else S(jx, jy)
        n = n - dt * Dc(fx, fy)
        acc = acc + dt * Dc(fx - jx, fy - jy)
        m = mx(div(Ex, Ey) - n - R0)
        if m > worst:
            worst, wstep = m, s
        wacc = max(wacc, mx(acc))
    print(f'T3 variant {variant}: max|R-R0| = {worst} = {float(worst)} (first reached at step {wstep});'
          f' closed-form drift max = {wacc}')

# single-step counterexample from the record: 6 nodes, dx = 1, dt = 1/2, j_x(0) = 1
j = np.array([Fr(1)] + [Fr(0)] * 5, dtype=object)
Sj = (np.roll(j, -1) + 2 * j + np.roll(j, 1)) / 4
dc = lambda f: (np.roll(f, -1) - np.roll(f, 1)) / 2
print('1-D example node 1: Dc j =', dc(j)[1], ' Dc Sj =', dc(Sj)[1], ' dR =', dt * (dc(Sj)[1] - dc(j)[1]))

c, hbar, me, e, eps0 = 299792458.0, 1.054571817e-34, 9.1093837015e-31, 1.602176634e-19, 8.8541878128e-12
print('T4 c*dt/dx =', c * 4.167e-18 / 2.5e-9, ' 1/sqrt(3) =', 1 / math.sqrt(3))
zeta = (3 * math.pi ** 2) ** (2 / 3) * hbar ** 2 / (5 * me)
ne = eps0 * me * 1.367e16 ** 2 / e ** 2
print('T5 zeta =', zeta, 'J m^2; n_e =', ne, 'm^-3; p =', zeta * ne ** (5 / 3), 'Pa')
