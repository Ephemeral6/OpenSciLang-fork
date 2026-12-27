"""Independent reference for small 4 x LX cylinders: full S^z sector, no spatial symmetry.
Bonds are generated from coordinates by distance (with y periodic), not by the C code's rule.
Usage: python ref.py LX NUP g k [dup]   -> lowest k eigenvalues (sparse Lanczos via eigsh)."""
import sys
from itertools import combinations
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

LX, NUP, g, k = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
dup = len(sys.argv) > 5
N = 4 * LX
pos = [(i // 4, i % 4) for i in range(N)]          # site i = y + 4x
bonds = []
for i, j in combinations(range(N), 2):
    dx = pos[j][0] - pos[i][0]
    dy = (pos[j][1] - pos[i][1]) % 4
    dy = min(dy, 4 - dy)
    d2 = dx * dx + dy * dy
    if d2 == 1:
        bonds.append((i, j, 1.0))
    elif d2 == 2:
        bonds.append((i, j, g))
if dup:
    bonds.append((0, 1, 1.0))
n1 = sum(1 for b in bonds if b[2] == 1.0)
print(f"# ref 4x{LX} N={N} bonds={len(bonds)} (J1-weight {n1})")
states = np.array([sum(1 << q for q in c) for c in combinations(range(N), NUP)], dtype=np.int64)
states.sort()
D = len(states)
diag = np.zeros(D)
rows, cols, vals = [], [], []
for i, j, J in bonds:
    bi = (states >> i) & 1
    bj = (states >> j) & 1
    par = bi == bj
    diag += np.where(par, 0.25 * J, -0.25 * J)
    idx = np.nonzero(~par)[0]
    t = states[idx] ^ ((1 << i) | (1 << j))
    rows.append(np.searchsorted(states, t))
    cols.append(idx)
    vals.append(np.full(len(idx), 0.5 * J))
Hm = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
Hm = Hm + sp.diags(diag)
asym = abs(Hm - Hm.T).max()
if D <= 20000:
    ev = np.linalg.eigvalsh(Hm.toarray())[:k]
else:
    ev = np.sort(eigsh(Hm, k=k, which="SA", tol=1e-13, ncv=max(4 * k, 60))[0])
print(f"# dim={D} max|H-H^T|={asym:.1e}")
print("E:", " ".join(f"{e:.13f}" for e in ev))
