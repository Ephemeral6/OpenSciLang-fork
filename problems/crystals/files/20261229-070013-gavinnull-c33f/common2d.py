"""Shared float helpers for the 2D triangular-lattice local theorem (search only, not proof)."""
import math
import numpy as np

A_NUM, A_DEN = 990193636287, 10**12          # reference spacing a (exact rational)
A = A_NUM / A_DEN
S3 = math.sqrt(3.0)


def norm2(m, n):
    return m * m + m * n + n * n


def vec(m, n):
    return np.array([A * (m + 0.5 * n), A * (S3 / 2) * n])


def bonds(R):
    """All lattice vectors 0<|X|<=R as (m,n,N)."""
    out = []
    M = int(R / A / 0.8) + 2
    for m in range(-M, M + 1):
        for n in range(-M, M + 1):
            N = norm2(m, n)
            if N and A * math.sqrt(N) <= R + 1e-12:
                out.append((m, n, N))
    return out


def Fp(p, q, y):
    """second divided difference of y^-p at (q,q,y); positive-term formula."""
    s = 0.0
    for j in range(p):
        for i in range(p - j):
            s += q ** (-2 - j - i) * y ** (i - p + j)
    return s


def K(q, y):
    return Fp(6, q, y) - 2 * Fp(3, q, y)


def wp(q):
    return -6 * q ** -7 + 6 * q ** -4


# D6 acting on integer labels (m,n) with e1=(1,0), e2=(1/2,sqrt3/2)
def rot60(mn):
    m, n = mn
    return (-n, m + n)


def refl(mn):          # reflection across the e1 axis: (x,y)->(x,-y)
    m, n = mn
    return (m + n, -n)


def group():
    gs = []
    for r in range(6):
        for f in range(2):
            gs.append((r, f))
    return gs


def act(g, mn):
    r, f = g
    if f:
        mn = refl(mn)
    for _ in range(r):
        mn = rot60(mn)
    return mn


def gmat(g):
    r, f = g
    th = r * math.pi / 3
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    F = np.diag([1.0, -1.0]) if f else np.eye(2)
    return R @ F


def orbits(R):
    seen = set()
    orbs = []
    for (m, n, N) in sorted(bonds(R), key=lambda t: (t[2], -t[0], -t[1])):
        if (m, n) in seen:
            continue
        orb = []
        for g in group():
            mn = act(g, (m, n))
            if mn not in orb:
                orb.append(mn)
        seen.update(orb)
        orbs.append(((m, n), N, orb))
    return orbs


def frame(X):
    r = np.linalg.norm(X)
    e = X / r
    return np.array([[e[0], -e[1]], [e[1], e[0]]])   # columns: radial, tangential


def on_mirror(mn):
    for g in group():
        if g != (0, 0) and act(g, mn) == mn:
            return True
    return False
