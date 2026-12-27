"""4x4 open J1-J2 square with weak wraparound bonds; own implementation (L43).

Bond groups by absolute coordinate difference (i<j, i=x+4y):
 (1,0),(0,1) -> coefficient 1 ; (1,1) -> g ; (3,0),(0,3) -> a ; (3,1),(1,3),(3,3) -> g*b
Integer matrices M_k = 4 * sum_{bonds in k} S_i.S_j on the S^z=0 basis, so 4H = M0 + g M2 + a Ma + (g b) Mc.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

L = 4
N = L * L
GROUPS = {"nn": {(1, 0), (0, 1)}, "nnn": {(1, 1)}, "a": {(3, 0), (0, 3)}, "c": {(3, 1), (1, 3), (3, 3)}}


def bonds(drop=None):
    out = {k: [] for k in GROUPS}
    for i in range(N):
        for j in range(i + 1, N):
            d = (abs(i % L - j % L), abs(i // L - j // L))
            for k, s in GROUPS.items():
                if d in s and (i, j) != drop:
                    out[k].append((i, j))
    return out


def basis():
    states = np.array([s for s in range(1 << N) if bin(s).count("1") == N // 2], dtype=np.int64)
    index = -np.ones(1 << N, dtype=np.int64)
    index[states] = np.arange(len(states))
    return states, index


STATES, INDEX = basis()
DIM = len(STATES)


def bond_matrix(blist):
    """Integer sparse matrix of 4*sum S_i.S_j over bonds (entries: diag +-1, offdiag 2)."""
    diag = np.zeros(DIM, dtype=np.int64)
    rows, cols = [], []
    for i, j in blist:
        bi = (STATES >> i) & 1
        bj = (STATES >> j) & 1
        same = bi == bj
        diag += np.where(same, 1, -1)
        r = np.nonzero(~same)[0]
        flipped = STATES[r] ^ ((1 << i) | (1 << j))
        rows.append(r)
        cols.append(INDEX[flipped])
    rows = np.concatenate(rows) if rows else np.zeros(0, np.int64)
    cols = np.concatenate(cols) if cols else np.zeros(0, np.int64)
    off = sp.csr_matrix((np.full(len(rows), 2, dtype=np.int64), (rows, cols)), shape=(DIM, DIM))
    return (off + sp.diags(diag, dtype=np.int64)).tocsr()


def matrices(drop=None):
    b = bonds(drop)
    return {k: bond_matrix(v) for k, v in b.items()}, b


def site_perm_matrix(perm):
    """Permutation of basis induced by site map i -> perm[i]."""
    new = np.zeros_like(STATES)
    for i in range(N):
        new |= ((STATES >> i) & 1) << perm[i]
    return INDEX[new]


def site(x, y):
    return x + L * y


PERM_RX = [site(L - 1 - (i % L), i // L) for i in range(N)]   # x -> 3-x
PERM_RD = [site(i // L, i % L) for i in range(N)]               # x <-> y
IDX_RX = site_perm_matrix(PERM_RX)
IDX_RD = site_perm_matrix(PERM_RD)
FULL = (1 << N) - 1
IDX_FLIP = INDEX[STATES ^ FULL]


def apply_idx(idx, v):
    w = np.empty_like(v)
    w[idx] = v
    return w


# Z-sector reduction: representatives with bit 15 = 0
REP = np.nonzero(((STATES >> (N - 1)) & 1) == 0)[0]
PART = IDX_FLIP[REP]


def zproj(z):
    """Isometry P (DIM x DIM/2) onto spin-flip parity z."""
    n = len(REP)
    r = np.concatenate([REP, PART])
    c = np.concatenate([np.arange(n), np.arange(n)])
    d = np.concatenate([np.ones(n), z * np.ones(n)]) / np.sqrt(2)
    return sp.csr_matrix((d, (r, c)), shape=(DIM, n))


PZ = {+1: zproj(+1), -1: zproj(-1)}


def ham4(M, g, a, c):
    return (M["nn"] + g * M["nnn"] + a * M["a"] + c * M["c"]).astype(float)


def low(M, g, a, b, z, k=4, c=None):
    """Lowest k eigenpairs of H (not 4H) in Z-sector z, vectors returned in full basis."""
    if c is None:
        c = g * b
    H = ham4(M, g, a, c) / 4.0
    P = PZ[z]
    Hz = (P.T @ H @ P).tocsr()
    rng = np.random.default_rng(12345)
    w, v = eigsh(Hz, k=k, which="SA", tol=0, v0=rng.standard_normal(Hz.shape[0]), ncv=max(30, 3 * k))
    o = np.argsort(w)
    return w[o], P @ v[:, o]


S2 = None


def s2_matrix():
    """S_tot^2 = 3N/4 + 2 sum_{i<j} S_i.S_j."""
    allb = [(i, j) for i in range(N) for j in range(i + 1, N)]
    return (bond_matrix(allb).astype(float) / 2.0 + sp.identity(DIM) * (3 * N / 4)).tocsr()


def quantum_numbers(v, S2m):
    v = v / np.linalg.norm(v)
    s2 = v @ (S2m @ v)
    rx = v @ apply_idx(IDX_RX, v)
    rd = v @ apply_idx(IDX_RD, v)
    zf = v @ apply_idx(IDX_FLIP, v)
    return s2, rx, rd, zf
