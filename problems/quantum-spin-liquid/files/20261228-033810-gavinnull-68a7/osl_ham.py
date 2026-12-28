"""Open 4x4 J1-J2 with cross-edge weak bonds; symmetry-adapted sector matrices.

Sites i = x + 4y.  S = sigma/2.  For each bond, 4 S_i.S_j = sigma_i.sigma_j (integer matrix).
4H = M0 + g*M2 + a*Ma + (g*b)*Mc,  classes by (|dx|,|dy|):
  M0: (1,0),(0,1)   M2: (1,1)   Ma: (3,0),(0,3)   Mc: (3,1),(1,3),(3,3)
"""
import itertools
import numpy as np
import scipy.sparse as sp

L = 4
N = L * L
XY = [(i % L, i // L) for i in range(N)]


def bond_classes(drop=(), swap_ab=False):
    cls = {"M0": [], "M2": [], "Ma": [], "Mc": []}
    for i, j in itertools.combinations(range(N), 2):
        if (i, j) in drop:
            continue
        d = (abs(XY[i][0] - XY[j][0]), abs(XY[i][1] - XY[j][1]))
        if d in ((1, 0), (0, 1)):
            cls["M0"].append((i, j))
        elif d == (1, 1):
            cls["M2"].append((i, j))
        elif d in ((3, 0), (0, 3)):
            cls["Ma"].append((i, j))
        elif d in ((3, 1), (1, 3), (3, 3)):
            cls["Mc"].append((i, j))
    return cls


# S^z_tot = 0 basis: 16-bit integers with 8 up spins
BASIS = np.array([c for c in range(1 << N) if bin(c).count("1") == N // 2], dtype=np.int64)
DIM = len(BASIS)


def index_of(confs):
    idx = np.searchsorted(BASIS, confs)
    assert np.all(BASIS[idx] == confs)
    return idx


def bond_matrix(bonds):
    """Integer sparse matrix of sum over bonds of sigma_i.sigma_j in the Sz=0 basis."""
    diag = np.zeros(DIM, dtype=np.int64)
    rows, cols = [], []
    for i, j in bonds:
        bi = (BASIS >> i) & 1
        bj = (BASIS >> j) & 1
        same = bi == bj
        diag += np.where(same, 1, -1)
        anti = np.nonzero(~same)[0]
        flipped = BASIS[anti] ^ ((1 << i) | (1 << j))
        rows.append(anti)
        cols.append(index_of(flipped))
    r = np.concatenate(rows + [np.arange(DIM)])
    c = np.concatenate(cols + [np.arange(DIM)])
    v = np.concatenate([np.full(sum(len(x) for x in rows), 2, dtype=np.int64), diag])
    return sp.csr_matrix((v, (r, c)), shape=(DIM, DIM), dtype=np.int64)


def class_matrices(**kw):
    return {k: bond_matrix(b) for k, b in bond_classes(**kw).items()}


def ham4(M, g, a, b):
    """4H as float sparse matrix."""
    return (M["M0"] + g * M["M2"] + a * M["Ma"] + (g * b) * M["Mc"]).astype(float)


# ---- symmetries (site permutations + global spin flip) ----
def site_perm(f):
    return np.array([f(*XY[i])[0] + L * f(*XY[i])[1] for i in range(N)])


RX = site_perm(lambda x, y: (L - 1 - x, y))   # axis reflection x -> 3-x
RD = site_perm(lambda x, y: (y, x))           # diagonal reflection x <-> y


def act(perm, confs):
    out = np.zeros_like(confs)
    for i in range(N):
        out |= ((confs >> i) & 1) << perm[i]
    return out


def compose(p, q):  # (p o q)[i] = p[q[i]]
    return p[q]


def group(gens):
    """BFS closure; gens = list of (perm, flip, char). Returns list of (perm, flip, char)."""
    ident = (tuple(range(N)), 0)
    elems = {ident: 1}
    frontier = [ident]
    while frontier:
        nxt = []
        for (p, f) in frontier:
            for (gp, gf, gc) in gens:
                q = (tuple(compose(np.array(gp), np.array(p))), f ^ gf)
                ch = elems[(p, f)] * gc
                if q not in elems:
                    elems[q] = ch
                    nxt.append(q)
                else:
                    assert abs(elems[q] - ch) < 1e-12, "character not a homomorphism"
        frontier = nxt
    return [(np.array(p), f, c) for (p, f), c in elems.items()]


def sector_basis(elems, int_cols=False):
    """Columns u_r = sum_g conj(chi(g)) |g r> for orbit representatives r (nonzero only).
    Returns (U normalized sparse, U unnormalized sparse, norms)."""
    imgs = []
    for p, f, c in elems:
        cf = act(p, BASIS)
        if f:
            cf = cf ^ ((1 << N) - 1)
        imgs.append(index_of(cf))
    imgs = np.array(imgs)            # (|G|, DIM)
    reps = np.nonzero(imgs.min(axis=0) == np.arange(DIM))[0]
    chis = np.array([np.conj(c) for _, _, c in elems])
    rows = imgs[:, reps].ravel()
    cols = np.repeat(np.arange(len(reps))[None, :], len(elems), axis=0).ravel()
    data = np.repeat(chis[:, None], len(reps), axis=1).ravel()
    real = np.all(np.abs(chis.imag) < 1e-12)
    if real:
        data = np.rint(data.real).astype(np.int64)
    U = sp.csc_matrix((data, (rows, cols)), shape=(DIM, len(reps)))
    U.sum_duplicates()
    norms = np.sqrt(np.asarray(abs(U).power(2).sum(axis=0)).ravel()) if real else \
        np.sqrt(np.asarray(U.multiply(U.conj()).sum(axis=0)).ravel().real)
    keep = norms > 1e-9
    U = U[:, np.nonzero(keep)[0]]
    norms = norms[keep]
    Un = U @ sp.diags(1.0 / norms)
    return Un.tocsc(), U.tocsc(), norms


def d4z_sector(px, pd, pz):
    return group([(RX, 0, px), (RD, 0, pd), (np.arange(N), 1, pz)])


def c4z_sector(omega, pz):
    rot = compose(RD, RX)
    return group([(rot, 0, omega), (np.arange(N), 1, pz)])


def project(M, Un):
    out = {}
    for k, m in M.items():
        out[k] = (Un.conj().T @ (m.astype(complex if np.iscomplexobj(Un.data) else float) @ Un)).toarray()
    return out


def allpair_matrix():
    return bond_matrix(list(itertools.combinations(range(N), 2)))
