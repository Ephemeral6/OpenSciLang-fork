import math
import time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

t0 = time.perf_counter()

# Spin-1/2 J1-J2 Heisenberg model on 4x4 periodic square lattice (torus):
# H = sum_{<i,j>} S_i . S_j + g * sum_{<<i,j>>} S_i . S_j
# S_i = sigma_i / 2, each bond counted ONCE.
L = 4
N = L * L

def idx(x, y):
    return (y % L) * L + (x % L)

# Build unique NN and NNN bonds (each pair counted once)
nn_bonds = set()
nnn_bonds = set()
for y in range(L):
    for x in range(L):
        i = idx(x, y)
        for dx, dy in [(1, 0), (0, 1)]:
            j = idx(x + dx, y + dy)
            nn_bonds.add((min(i, j), max(i, j)))
        for dx, dy in [(1, 1), (1, -1)]:
            j = idx(x + dx, y + dy)
            nnn_bonds.add((min(i, j), max(i, j)))

nn_bonds = sorted(nn_bonds)
nnn_bonds = sorted(nnn_bonds)
assert len(nn_bonds) == 2 * N and len(nnn_bonds) == 2 * N
print(f"4x4 torus: N={N}, |NN|={len(nn_bonds)}, |NNN|={len(nnn_bonds)} (each bond counted once)")

# Sz = 0 sector basis (dim = C(16, 8) = 12870)
states = np.array([s for s in range(1 << N) if s.bit_count() == N // 2], dtype=np.int32)
dim = len(states)
assert dim == math.comb(N, N // 2)
lut = np.full(1 << N, -1, dtype=np.int32)
lut[states] = np.arange(dim, dtype=np.int32)

def build_H_bonds(bonds):
    rows = []
    cols = []
    vals = []
    diag = np.zeros(dim, dtype=np.float64)
    idx_arr = np.arange(dim, dtype=np.int32)
    for i, j in bonds:
        bi = (states >> i) & 1
        bj = (states >> j) & 1
        same = (bi == bj)
        diag += np.where(same, 0.25, -0.25)
        diff = ~same
        flipped = states[diff] ^ ((1 << i) | (1 << j))
        r = idx_arr[diff]
        c = lut[flipped]
        rows.append(r)
        cols.append(c)
        vals.append(np.full(r.size, 0.5, dtype=np.float64))
    rows.append(idx_arr)
    cols.append(idx_arr)
    vals.append(diag)
    return coo_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(dim, dim),
    ).tocsr()

H1 = build_H_bonds(nn_bonds)
H2 = build_H_bonds(nnn_bonds)
print(f"Built sparse H1 (nnz={H1.nnz}) and H2 (nnz={H2.nnz}) in {time.perf_counter()-t0:.2f}s")

gs = [0.0, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 1.0]
print(f"{'g':>6s} | {'E0 (total)':>16s} | {'E0/N':>16s} | {'4*E0/N (Pauli)':>16s}")
for g in gs:
    H = H1 if g == 0.0 else (H1 + g * H2)
    ev = eigsh(H, k=1, which="SA", tol=1e-12, return_eigenvectors=False)[0]
    print(f"{g:6.2f} | {ev:16.10f} | {ev/N:16.10f} | {4*ev/N:16.10f}")

# Negative control: check N=16 E0(g=0) against problem statement reference -11.2284832
ev0 = eigsh(H1, k=1, which="SA", tol=1e-12, return_eigenvectors=False)[0]
assert abs(ev0 - (-11.2284832)) < 1e-6, ev0
print(f"Control check g=0: diff vs -11.2284832 = {ev0 - (-11.2284832):+.3e}")
print(f"Total elapsed: {time.perf_counter()-t0:.2f}s")
