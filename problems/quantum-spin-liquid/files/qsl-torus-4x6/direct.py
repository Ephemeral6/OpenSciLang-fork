"""Independent check without any symmetry: full Sz=0 sector of the Lx x Ly torus, lowest levels.

usage: python direct.py Lx Ly nev g1 [g2 ...]
Bonds by minimum-image distance (|r|^2 = 1 -> J1, 2 -> J2), each unordered pair once.
H = sum_J1 S_i.S_j + g sum_J2 S_i.S_j with S = sigma/2.  Prints total energies.
"""
import sys, time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

Lx, Ly, nev = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
gs = [float(x) for x in sys.argv[4:]]
N = Lx * Ly
J1, J2 = [], []
for i in range(N):
    for j in range(i + 1, N):
        dx = abs(i % Lx - j % Lx); dx = min(dx, Lx - dx)
        dy = abs(i // Lx - j // Lx); dy = min(dy, Ly - dy)
        if dx * dx + dy * dy == 1:
            J1.append((i, j))
        elif dx * dx + dy * dy == 2:
            J2.append((i, j))
print("bonds", len(J1), len(J2), flush=True)
t0 = time.time()
# Sz = 0 basis by unpacking bits
chunks = []
for start in range(0, 1 << N, 1 << 22):
    s = np.arange(start, min(start + (1 << 22), 1 << N), dtype=np.uint32)
    bits = np.unpackbits(s.view(np.uint8).reshape(-1, 4), axis=1)
    chunks.append(s[bits.sum(axis=1) == N // 2])
basis = np.concatenate(chunks).astype(np.int64)
D = len(basis)
print("dim", D, "%.1fs" % (time.time() - t0), flush=True)


def build(bl):
    diag = np.zeros(D)
    rows, cols = [], []
    for i, j in bl:
        bi = (basis >> i) & 1
        bj = (basis >> j) & 1
        anti = bi != bj
        diag += np.where(anti, -0.25, 0.25)
        src = np.nonzero(anti)[0]
        tgt = np.searchsorted(basis, basis[src] ^ ((1 << i) | (1 << j)))
        rows.append(tgt.astype(np.int32)); cols.append(src.astype(np.int32))
    r = np.concatenate(rows); c = np.concatenate(cols)
    off = sp.csr_matrix((np.full(len(r), 0.5), (r, c)), shape=(D, D))
    return off + sp.diags(diag)


H1 = build(J1)
H2 = build(J2)
print("built %.1fs nnz %d %d" % (time.time() - t0, H1.nnz, H2.nnz), flush=True)
for g in gs:
    H = (H1 + g * H2).tocsr()
    w, v = eigsh(H, k=nev, which="SA", tol=1e-12, ncv=max(3 * nev, 40))
    o = np.argsort(w)
    w = w[o]
    res = [np.linalg.norm(H @ v[:, k] - w[k] * v[:, k]) for k in o]
    print("g=%.4f levels %s maxres %.1e  %.1fs" % (g, " ".join("%.12f" % x for x in w), max(res), time.time() - t0), flush=True)
