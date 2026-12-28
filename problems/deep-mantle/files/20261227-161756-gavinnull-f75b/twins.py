"""Own construction of 'twin' profiles rho0(1+q), rho0(1-q): same M2 h2,k2 (full nonlinear solve),
mass and moment of inertia unchanged, |q|<=0.006. Fixed-velocity parametrisation."""
import sys
import numpy as np
from anal import layer_int, R_CMB
import lp3
from love import Model, love

OM = 2 * np.pi * 1.93227362 / 86400.0


def build(a, e, x, c, phi):
    q = a * (x + phi @ c)
    shells = [(R_CMB, R_CMB + 100.0, 1 + a)] + [(R_CMB + u, R_CMB + v, 1 + qq) for u, v, qq in zip(e[:-1], e[1:], q)]
    shm = [(R_CMB, R_CMB + 100.0, 1 - a)] + [(R_CMB + u, R_CMB + v, 1 - qq) for u, v, qq in zip(e[:-1], e[1:], q)]
    return q, shells, shm


def F(a, e, x, c, phi, Am, Ac, m0, c0, full=False):
    q, sp, sm = build(a, e, x, c, phi)
    rp = love(Model(sp, 'fv'), omega_si=OM)
    rm = love(Model(sm, 'fv'), omega_si=OM)
    dM = (a * m0 + Am @ q) / m0
    dC = (a * c0 + Ac @ q) / c0
    f = np.array([dM, dC, rp['h'] - rm['h'], rp['k'] - rm['k']])
    if full:
        return f, q, rp, rm
    return f


def run(H, a):
    t, e, x = lp3.lp(int(H), 5)  # 5-km layers, exact FD kernels
    e = np.array(e, dtype=float)
    mid = 0.5 * (e[:-1] + e[1:])
    s = 2 * (mid - 100) / (H - 100) - 1
    phi = np.vstack([np.polynomial.legendre.legval(s, np.eye(4)[i]) for i in range(4)]).T * 1e-3
    Am = np.array([4 * np.pi * layer_int(R_CMB + u, R_CMB + v, 2) for u, v in zip(e[:-1], e[1:])])
    Ac = np.array([8 * np.pi / 3 * layer_int(R_CMB + u, R_CMB + v, 4) for u, v in zip(e[:-1], e[1:])])
    m0 = 4 * np.pi * layer_int(R_CMB, R_CMB + 100, 2)
    c0 = 8 * np.pi / 3 * layer_int(R_CMB, R_CMB + 100, 4)
    c = np.zeros(4)
    for it in range(6):
        f = F(a, e, x, c, phi, Am, Ac, m0, c0)
        print('H=%g it=%d F=%s' % (H, it, f)); sys.stdout.flush()
        if np.max(np.abs(f)) < 1e-14:
            break
        J = np.zeros((4, 4))
        for j in range(4):
            dc = np.zeros(4); dc[j] = 1e-2
            J[:, j] = (F(a, e, x, c + dc, phi, Am, Ac, m0, c0) - f) / 1e-2
        c = c - np.linalg.solve(J, f)
    f, q, rp, rm = F(a, e, x, c, phi, Am, Ac, m0, c0, full=True)
    r0 = love(Model(), omega_si=OM)
    print('RESULT H=%g bottom=+-%.4f%% LP t*=%.6f max|q_upper|=%.6f%%' % (H, 100 * a, t, 100 * np.max(np.abs(q))))
    print('  ref   h=%.10f k=%.10f l=%.10f' % (r0['h'], r0['k'], r0['l']))
    print('  plus  h=%.12f k=%.12f l=%.12f mass=%.9e' % (rp['h'], rp['k'], rp['l'], rp['mass']))
    print('  minus h=%.12f k=%.12f l=%.12f mass=%.9e' % (rm['h'], rm['k'], rm['l'], rm['mass']))
    print('  diff  dh=%.3e dk=%.3e dl=%.3e  relmass=%.2e relMoI=%.2e' % (rp['h'] - rm['h'], rp['k'] - rm['k'], rp['l'] - rm['l'], f[0], f[1]))
    sys.stdout.flush()


if __name__ == '__main__':
    for H, a in ((391.0, 0.00075), (667.0, 0.002), (1050.0, 0.006)):
        run(H, a)
