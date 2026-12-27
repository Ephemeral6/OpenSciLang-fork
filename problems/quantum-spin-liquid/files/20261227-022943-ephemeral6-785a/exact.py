"""High-precision ground-state energy of the 4x4 torus in the fully symmetric
sector (k=0, C4v A1, spin-flip even, Sz=0; 107 orbits).
Integer orbit sums v_r = sum_g g|r>; A_rs = v_r^T (4H) v_s, N_r = v_r^T v_r.
E is the lowest eigenvalue of N^{-1/2} A N^{-1/2} / 4, computed with mpmath.
Usage: python exact.py g1 g2 ...   (g as decimal strings)"""
import sys
import numpy as np
import mpmath as mp
import ed
from dims import group, C4V

mp.mp.dps = 45
st, idx = ed.basis(8)
D = len(st)
nn, dd = ed.bonds(True)
H1 = (4 * ed.bond_matrix(st, idx, nn)).astype(np.int64)   # integer matrices
H2 = (4 * ed.bond_matrix(st, idx, dd)).astype(np.int64)
assert abs(H1 - 4 * ed.bond_matrix(st, idx, nn)).max() == 0

perms = group(4, C4V)
F = ed.flip_matrix(st, idx)
ops = []
for p in perms:
    P = ed.perm_matrix(st, idx, p)
    ops += [P, F @ P]
# image arrays: column r of each permutation-like operator has a single 1
imgs = []
for O in ops:
    c = O.tocoo()
    img = np.empty(D, dtype=np.int64)
    img[c.col] = c.row
    imgs.append(img)
imgs = np.array(imgs)
seen = np.zeros(D, bool)
reps = []
for r in range(D):
    if not seen[r]:
        seen[imgs[:, r]] = True
        reps.append(r)
print("orbits:", len(reps))
V = np.zeros((D, len(reps)), dtype=np.int64)
for c, r in enumerate(reps):
    np.add.at(V[:, c], imgs[:, r], 1)
A1 = V.T @ (H1 @ V)
A2 = V.T @ (H2 @ V)
Nn = np.diag(V.T @ V)
# exactness: V spans an H-invariant space (H V = V X for rational X); check residual in floats
X = np.linalg.solve((V.T @ V).astype(float), (V.T @ ((H1 + H2) @ V)).astype(float))
print("invariance residual:", np.abs((H1 + H2) @ V - V @ X).max())


def E0(gs):
    g = mp.mpf(gs)
    n = len(reps)
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            M[i, j] = (int(A1[i, j]) + g * int(A2[i, j])) / (4 * mp.sqrt(int(Nn[i]) * int(Nn[j])))
    w = mp.eigsy(M, eigvals_only=True)
    return min(w)


if __name__ == "__main__":
    for gs in sys.argv[1:]:
        e = E0(gs)
        print(f"g={gs} E0={mp.nstr(e, 35)} E0/16={mp.nstr(e/16, 35)}")
