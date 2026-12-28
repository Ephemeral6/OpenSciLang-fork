"""Shared float helpers: HCP geometry, divided differences, minorant family, Bloch symbol."""
import numpy as np, json

A_STR, H_STR = '0.971273859360120079', '0.792930158304216437'
a = float(A_STR); h = float(H_STR)
e1 = np.array([1.0, 0, 0]); e2 = np.array([0.5, np.sqrt(3) / 2, 0]); ez = np.array([0, 0, 1.0])
bvec = (e1 + e2) / 3
Pm = np.array([a * e1, a * e2, 2 * h * ez]).T
Brec = 2 * np.pi * np.linalg.inv(Pm).T          # columns b1,b2,b3


def vec(m1, m2, k):
    return a * (m1 * e1 + m2 * e2 + (k % 2) * bvec) + k * h * ez


def bond_list(R):
    """all bonds from an A site with 0<r<=R as (m1,m2,k)."""
    out = []
    M = int(R / 0.7) + 2
    for m1 in range(-M - 2, M + 3):
        for m2 in range(-M - 2, M + 3):
            for k in range(-M, M + 1):
                X = vec(m1, m2, k)
                r = np.linalg.norm(X)
                if 0 < r <= R:
                    out.append((m1, m2, k))
    return out


def Dn(n, q, y):
    return sum((n + 1 - j) / (q ** (n + 2 - j) * y ** j) for j in range(1, n + 1))


def Kf(q, y):
    return Dn(6, q, y) - 2 * Dn(3, q, y)


def wp(s):
    return -6 * s ** -7 + 6 * s ** -4


def analytic(X, rho):
    q = X @ X; r = np.sqrt(q)
    Klo = Kf(q, (r - rho) ** 2)   # K(q,.) nondecreasing on the range for r>=1.37 (w'''>=0)
    eps = min(1.0, rho / (2 * r))
    k = Klo * (1 + eps); g = wp(q) + Klo * (1 + 1 / eps) * rho ** 2
    return g * np.eye(3) + 4 * k * np.outer(X, X)


def sym6(m):
    m = np.asarray(m)
    return np.array([[m[0], m[3], m[4]], [m[3], m[1], m[5]], [m[4], m[5], m[2]]])


def family(jsonfile, RFIX, shrink=0.0):
    """returns lists (AA vectors, AA forms), (AB vectors, AB forms) for all bonds r<=RFIX."""
    d = json.load(open(jsonfile))
    rho = 2 * d['delta'] * a
    free = {}
    for b in d['bonds']:
        X = np.array(b['X']) if 'X' in b else vec(*b['idx'])
        free[tuple(np.round(X, 8))] = sym6(b['M']) - shrink * np.eye(3)
    AA, MAA, AB, MAB = [], [], [], []
    for (m1, m2, k) in bond_list(RFIX):
        X = vec(m1, m2, k)
        key = tuple(np.round(X, 8)); nkey = tuple(np.round(-X, 8))
        if key in free:
            M = free[key]
        elif k % 2 == 0 and nkey in free:
            M = free[nkey]
        else:
            assert np.linalg.norm(X) > d['rfree'] - 1e-9, X
            M = analytic(X, rho)
        if k % 2 == 0:
            AA.append(X); MAA.append(M)
        else:
            AB.append(X); MAB.append(M)
    return d, rho, np.array(AA), np.array(MAA), np.array(AB), np.array(MAB)


def symbols(K, AA, MAA, AB, MAB):
    """batch Bloch symbols P(k) (nk,6,6) for k rows of K (phase convention: actual positions)."""
    c = 2 * np.sin(K @ AA.T / 2) ** 2
    D = np.einsum('kb,bij->kij', c, MAA) + MAB.sum(0)[None]
    C = np.einsum('kb,bij->kij', np.exp(1j * (K @ AB.T)), MAB)
    top = np.concatenate([D + 0j, -C], axis=2)
    bot = np.concatenate([-np.conj(np.transpose(C, (0, 2, 1))), D + 0j], axis=2)
    return np.concatenate([top, bot], axis=1)


def scaleT(t):
    I = np.eye(3)
    return np.block([[I / t, -I / 2], [I / t, I / 2]])
