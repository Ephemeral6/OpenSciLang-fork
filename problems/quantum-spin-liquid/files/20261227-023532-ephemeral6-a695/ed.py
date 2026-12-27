"""4x4 J1-J2 Heisenberg model: independent exact diagonalisation (own code).

Sites i = x + 4y.  B_ij = S_i.S_j with S = sigma/2.  H = H1 + g H2.
Basis: fixed number of up spins (bit=1 means up).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

L = 4
N = L * L


def site(x, y):
    return x + L * y


def bonds(periodic=True, wrap=True):
    """Nearest-neighbour and diagonal bond lists (unordered pairs, once each).
    wrap=False is an error-injection switch: coordinates not reduced mod L but
    still kept as if periodic (used only as a negative control)."""
    nn, dd = [], []
    for y in range(L):
        for x in range(L):
            for (dx, dy), lst in (((1, 0), nn), ((0, 1), nn), ((1, 1), dd), ((1, -1), dd)):
                X, Y = x + dx, y + dy
                if periodic:
                    if wrap:
                        X %= L
                        Y %= L
                    elif not (0 <= X < L and 0 <= Y < L):
                        continue
                elif not (0 <= X < L and 0 <= Y < L):
                    continue
                a, b = site(x, y), site(X, Y)
                lst.append((min(a, b), max(a, b)))
    return nn, dd


def bonds_by_distance(periodic=True):
    """Second, independent bond generator: enumerate i<j, classify by
    (minimum-image) squared distance 1 or 2."""
    nn, dd = [], []
    for i in range(N):
        for j in range(i + 1, N):
            dx = abs(i % L - j % L)
            dy = abs(i // L - j // L)
            if periodic:
                dx, dy = min(dx, L - dx), min(dy, L - dy)
            d2 = dx * dx + dy * dy
            if d2 == 1:
                nn.append((i, j))
            elif d2 == 2:
                dd.append((i, j))
    return sorted(nn), sorted(dd)


def basis(nup):
    st = np.array([s for s in range(1 << N) if bin(s).count("1") == nup], dtype=np.int64)
    idx = -np.ones(1 << N, dtype=np.int64)
    idx[st] = np.arange(len(st))
    return st, idx


def bond_matrix(st, idx, blist):
    """sum over bonds of S_i.S_j as a sparse matrix (duplicates counted)."""
    D = len(st)
    diag = np.zeros(D)
    rows, cols = [], []
    for (i, j) in blist:
        bi = (st >> i) & 1
        bj = (st >> j) & 1
        same = bi == bj
        diag += np.where(same, 0.25, -0.25)
        k = np.nonzero(~same)[0]
        rows.append(k)
        cols.append(idx[st[k] ^ ((1 << i) | (1 << j))])
    rows = np.concatenate(rows) if rows else np.zeros(0, int)
    cols = np.concatenate(cols) if cols else np.zeros(0, int)
    M = sp.coo_matrix((np.full(len(rows), 0.5), (rows, cols)), shape=(D, D)).tocsr()
    return (M + sp.diags(diag)).tocsr()


def allpairs():
    return [(i, j) for i in range(N) for j in range(i + 1, N)]


def S2_matrix(st, idx):
    return (2.0 * bond_matrix(st, idx, allpairs()) + sp.identity(len(st)) * 0.75 * N).tocsr()


def perm_matrix(st, idx, p):
    """Operator moving the spin on site i to site p[i]."""
    new = np.zeros_like(st)
    for i in range(N):
        new |= ((st >> i) & 1) << p[i]
    D = len(st)
    return sp.csr_matrix((np.ones(D), (idx[new], np.arange(D))), shape=(D, D))


def flip_matrix(st, idx):
    D = len(st)
    return sp.csr_matrix((np.ones(D), (idx[st ^ ((1 << N) - 1)], np.arange(D))), shape=(D, D))


# lattice symmetries
def p_tx():
    return [site((i % L + 1) % L, i // L) for i in range(N)]


def p_ty():
    return [site(i % L, (i // L + 1) % L) for i in range(N)]


def p_rot(cx=0.0, cy=0.0):
    """90 deg rotation about (cx,cy): (x,y)->(cx-(y-cy), cy+(x-cx)), mod L."""
    out = []
    for i in range(N):
        x, y = i % L, i // L
        X = cx - (y - cy)
        Y = cy + (x - cx)
        out.append(site(int(round(X)) % L, int(round(Y)) % L))
    return out


def p_mirx(cx=0.0):
    """x -> 2cx - x (axis mirror)."""
    return [site(int(round(2 * cx - i % L)) % L, i // L) for i in range(N)]


def p_diag():
    """x <-> y (diagonal mirror)."""
    return [site(i // L, i % L) for i in range(N)]


def parity_blocks(st, idx):
    """Isometries V_even, V_odd onto spin-flip eigenspaces (Sz=0 only)."""
    full = (1 << N) - 1
    rep = st[st < (st ^ full)]
    a = idx[rep]
    b = idx[rep ^ full]
    D, R = len(st), len(rep)
    c = np.arange(R)
    r2 = 1 / np.sqrt(2)
    Ve = sp.csr_matrix((np.r_[np.full(R, r2), np.full(R, r2)], (np.r_[a, b], np.r_[c, c])), shape=(D, R))
    Vo = sp.csr_matrix((np.r_[np.full(R, r2), np.full(R, -r2)], (np.r_[a, b], np.r_[c, c])), shape=(D, R))
    return Ve, Vo


def lowest(H, k, tol=1e-13, v0=None):
    w, v = eigsh(H, k=k, which="SA", tol=tol, ncv=max(2 * k + 20, 40), v0=v0)
    o = np.argsort(w)
    return w[o], v[:, o]


def cluster(w, tol):
    groups, cur = [], [0]
    for n in range(1, len(w)):
        if w[n] - w[cur[-1]] < tol:
            cur.append(n)
        else:
            groups.append(cur)
            cur = [n]
    groups.append(cur)
    return groups
