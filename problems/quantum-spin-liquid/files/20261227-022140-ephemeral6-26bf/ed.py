"""Independent ED of the spin-1/2 J1-J2 model on 4x4 (torus / open).

Written from scratch for verifying record qsl-torus-4x4; does not import or run
any program of the original record.  Conventions: i = x + 4y, S = sigma/2,
H = H1 + g H2, each pair counted once.  Basis: S^z_tot = 0 (or given n_up).
"""
import itertools
import numpy as np
import scipy.sparse as sp

L = 4
N = L * L


def site(x, y):
    return (x % L) + L * (y % L)


def bonds(periodic=True, dup_nn=False, half_nnn=False):
    nn, nnn = [], []
    for y in range(L):
        for x in range(L):
            for dx, dy in [(1, 0), (0, 1)]:
                X, Y = x + dx, y + dy
                if periodic or (0 <= X < L and 0 <= Y < L):
                    nn.append(tuple(sorted((site(x, y), site(X, Y)))))
            nnn_dirs = [(1, 1)] if half_nnn else [(1, 1), (1, -1)]
            for dx, dy in nnn_dirs:
                X, Y = x + dx, y + dy
                if periodic or (0 <= X < L and 0 <= Y < L):
                    nnn.append(tuple(sorted((site(x, y), site(X, Y)))))
    if dup_nn:  # error injection: count bond (0,1) twice
        nn.append((0, 1))
    return nn, nnn


def bonds_by_distance(periodic=True):
    """Second, independent enumeration: all pairs i<j grouped by squared distance."""
    nn, nnn = [], []
    for i, j in itertools.combinations(range(N), 2):
        xi, yi, xj, yj = i % L, i // L, j % L, j // L
        dx, dy = abs(xi - xj), abs(yi - yj)
        if periodic:
            dx, dy = min(dx, L - dx), min(dy, L - dy)
        d2 = dx * dx + dy * dy
        if d2 == 1:
            nn.append((i, j))
        elif d2 == 2:
            nnn.append((i, j))
    return nn, nnn


def basis(nup):
    s = np.arange(1 << N, dtype=np.int64)
    pc = np.zeros_like(s)
    for b in range(N):
        pc += (s >> b) & 1
    return s[pc == nup]


def index_of(states, b):
    idx = np.searchsorted(b, states)
    assert np.all(b[idx] == states)
    return idx


def bond_op(blist, b):
    """Sum over bonds of S_i.S_j as a sparse matrix on basis b."""
    D = len(b)
    diag = np.zeros(D)
    rows, cols, vals = [], [], []
    ar = np.arange(D)
    for i, j in blist:
        bi = (b >> i) & 1
        bj = (b >> j) & 1
        same = bi == bj
        diag += np.where(same, 0.25, -0.25)
        m = ~same
        flipped = b[m] ^ ((1 << i) | (1 << j))
        rows.append(index_of(flipped, b))
        cols.append(ar[m])
        vals.append(np.full(m.sum(), 0.5))
    rows.append(ar); cols.append(ar); vals.append(diag)
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))


def all_pairs():
    return list(itertools.combinations(range(N), 2))


def S2_op(b):
    return 0.75 * N * sp.identity(len(b), format="csr") + 2.0 * bond_op(all_pairs(), b)


def perm_image(perm, b):
    """perm[i] = image site of site i; returns index array: basis state k -> index of permuted state."""
    out = np.zeros_like(b)
    for i in range(N):
        out |= ((b >> i) & 1) << perm[i]
    return index_of(out, b)


def perm_matrix(perm, b):
    img = perm_image(perm, b)
    D = len(b)
    return sp.csr_matrix((np.ones(D), (img, np.arange(D))), shape=(D, D))


def flip_image(b):
    return index_of(b ^ ((1 << N) - 1), b)


def translation(a, c):
    return [site(i % L + a, i // L + c) for i in range(N)]


def pg_perm(kind, center=0.0):
    """Point-group permutations. center=0 about site 0 (torus), 1.5 for open lattice."""
    out = []
    for i in range(N):
        x, y = i % L - center, i // L - center
        if kind == "mx":
            X, Y = -x, y
        elif kind == "md":
            X, Y = y, x
        elif kind == "c4":
            X, Y = -y, x
        X, Y = X + center, Y + center
        out.append(site(int(round(X)), int(round(Y))))
    return out


def sym_blocks(b, use_flip=True):
    """Momentum (x spin-flip parity) adapted orthonormal bases as sparse D x d matrices.

    Returns dict {(kx, ky, p): V} with k in units of pi/2 and p in {+1,-1} (or 0 if no flip)."""
    D = len(b)
    trans = [(a, c, perm_image(translation(a, c), b)) for a in range(L) for c in range(L)]
    flip = flip_image(b) if use_flip else None
    # group elements: (a, c, f)
    elems = []
    for a, c, img in trans:
        elems.append((a, c, 0, img))
        if use_flip:
            elems.append((a, c, 1, flip[img]))
    allimg = np.stack([e[3] for e in elems])  # G x D
    rep = allimg.min(axis=0)
    reps = np.unique(rep)
    out = {}
    plist = [1, -1] if use_flip else [0]
    for kx in range(L):
        for ky in range(L):
            for p in plist:
                rows, cols, vals = [], [], []
                for (a, c, f, img) in elems:
                    ch = np.exp(-1j * np.pi / 2 * (kx * a + ky * c)) * (p ** f if use_flip else 1)
                    rows.append(img[reps]); cols.append(np.arange(len(reps))); vals.append(np.full(len(reps), ch))
                V = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                                  shape=(D, len(reps))).tocsc()
                nrm = np.sqrt(np.asarray(abs(V.multiply(V.conj()).sum(axis=0))).ravel())
                keep = nrm > 1e-9
                V = V[:, keep] @ sp.diags(1.0 / nrm[keep])
                out[(kx, ky, p)] = sp.csc_matrix(V)
    return out
