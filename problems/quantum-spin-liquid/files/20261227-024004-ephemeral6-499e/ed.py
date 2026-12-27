"""Exact diagonalisation of the spin-1/2 J1-J2 Heisenberg model on small square-lattice clusters.

Written independently by the record author (Ephemeral6 / Claude Opus 5.5).  Only NumPy and SciPy.
Conventions: S = sigma/2, hbar = 1, B_ij = S_i.S_j, H = H1 + g*H2 (J1 = 1).
Basis: S^z_tot = 0 bit strings; bit i set = spin up at site i.
Momentum states |k,r> = sum_t exp(-i k.t) T_t |r>, so that T_a |k,r> = exp(+i k.a) |k,r>.
"""
import numpy as np
import scipy.sparse as sp
from itertools import combinations


# ---------------------------------------------------------------- geometry
def torus_sites(L1, L2):
    """Generic torus defined by two lattice vectors L1, L2 (integer 2-vectors).
    Returns coordinates of N sites (canonical representatives) and a function wrapping coordinates."""
    L1 = np.array(L1); L2 = np.array(L2)
    M = np.array([L1, L2]).T  # columns
    N = abs(int(round(np.linalg.det(M))))
    Minv = np.linalg.inv(M)

    def canon(r):
        r = np.array(r, dtype=float)
        c = Minv @ r
        c = c - np.floor(c + 1e-9)
        rr = M @ c
        return tuple(int(round(v)) for v in rr)

    sites = []
    seen = {}
    R = int(abs(L1).sum() + abs(L2).sum()) + 1
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            c = canon((x, y))
            if c not in seen:
                seen[c] = len(sites)
                sites.append(c)
    assert len(sites) == N, (len(sites), N)
    return sites, seen, canon


def torus_bonds(L1, L2):
    sites, index, canon = torus_sites(L1, L2)
    nn, nnn = [], []
    for i, (x, y) in enumerate(sites):
        for d, lst in (((1, 0), nn), ((0, 1), nn), ((1, 1), nnn), ((1, -1), nnn)):
            j = index[canon((x + d[0], y + d[1]))]
            lst.append((i, j))
    return sites, index, canon, nn, nnn


def rect_torus(Lx, Ly):
    """Rectangular Lx x Ly torus with site index i = x + Lx*y (as in the verified record)."""
    sites = [(x, y) for y in range(Ly) for x in range(Lx)]
    idx = {s: n for n, s in enumerate(sites)}
    canon = lambda r: (r[0] % Lx, r[1] % Ly)
    nn, nnn = [], []
    for (x, y) in sites:
        i = idx[(x, y)]
        nn.append((i, idx[canon((x + 1, y))])); nn.append((i, idx[canon((x, y + 1))]))
        nnn.append((i, idx[canon((x + 1, y + 1))])); nnn.append((i, idx[canon((x + 1, y - 1))]))
    return sites, idx, canon, nn, nnn


def check_bonds(bonds):
    """Return (count, number of distinct unordered pairs, list of duplicates/self loops)."""
    pairs = [tuple(sorted(b)) for b in bonds]
    bad = [p for p in pairs if p[0] == p[1]]
    seen, dup = set(), []
    for p in pairs:
        if p in seen:
            dup.append(p)
        seen.add(p)
    return len(bonds), len(seen), dup + bad


# ---------------------------------------------------------------- basis and operators
def sz_basis(N, nup):
    states = np.array(sorted(sum(1 << i for i in c) for c in combinations(range(N), nup)), dtype=np.int64)
    return states


class Basis:
    def __init__(self, N, nup=None):
        self.N = N
        if nup is None:
            nup = N // 2
        self.states = sz_basis(N, nup)
        self.D = len(self.states)

    def index(self, s):
        k = np.searchsorted(self.states, s)
        k = np.minimum(k, self.D - 1)
        ok = self.states[k] == s
        return k, ok


def bond_operator(basis, bonds, weights=None):
    """Sparse matrix of sum_b w_b S_i.S_j in the given basis."""
    st = basis.states
    D = basis.D
    diag = np.zeros(D)
    rows, cols, vals = [], [], []
    if weights is None:
        weights = [1.0] * len(bonds)
    ar = np.arange(D)
    for (i, j), w in zip(bonds, weights):
        bi = (st >> i) & 1
        bj = (st >> j) & 1
        par = bi == bj
        diag += w * np.where(par, 0.25, -0.25)
        anti = ~par
        flipped = st[anti] ^ ((1 << i) | (1 << j))
        k, ok = basis.index(flipped)
        assert ok.all()
        rows.append(k); cols.append(ar[anti]); vals.append(np.full(anti.sum(), 0.5 * w))
    rows = np.concatenate(rows + [ar]); cols = np.concatenate(cols + [ar]); vals = np.concatenate(vals + [diag])
    return sp.csr_matrix((vals, (rows, cols)), shape=(D, D))


def total_spin_sq(basis):
    N = basis.N
    allpairs = list(combinations(range(N), 2))
    S2 = 2 * bond_operator(basis, allpairs)
    return S2 + 0.75 * N * sp.identity(basis.D, format="csr")


def permute_states(states, perm):
    """Apply site permutation i -> perm[i] to bit strings."""
    out = np.zeros_like(states)
    for i, p in enumerate(perm):
        out |= ((states >> i) & 1) << p
    return out


def perm_matrix(basis, perm):
    img = permute_states(basis.states, perm)
    k, ok = basis.index(img)
    assert ok.all()
    return sp.csr_matrix((np.ones(basis.D), (k, np.arange(basis.D))), shape=(basis.D, basis.D))


# ---------------------------------------------------------------- momentum blocks
def momentum_projector(basis, translations, kvec_phase):
    """translations: list of (perm, tvec).  kvec_phase(tvec) returns k.t.
    Returns sparse D x n matrix with orthonormal columns spanning the momentum sector."""
    st = basis.states
    imgs = np.array([permute_states(st, p) for p, _ in translations])  # (nT, D)
    rep = imgs.min(axis=0)
    isrep = rep == st
    reps = np.nonzero(isrep)[0]
    col_of = -np.ones(basis.D, dtype=np.int64)
    col_of[reps] = np.arange(len(reps))
    rows, cols, vals = [], [], []
    for (p, t), im in zip(translations, imgs):
        k, ok = basis.index(im[reps])
        rows.append(k); cols.append(np.arange(len(reps)))
        vals.append(np.full(len(reps), np.exp(-1j * kvec_phase(t))))
    U = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(basis.D, len(reps))).tocsc()
    U.sum_duplicates()
    norms = np.sqrt(np.asarray(abs(U.multiply(U.conj())).sum(axis=0)).ravel())
    keep = norms > 1e-9
    U = U[:, keep] @ sp.diags(1.0 / norms[keep])
    return U.tocsc()
