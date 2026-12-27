"""Control for the complex Bloch assembly: the full constrained spectrum of an
explicit n x 1 x 1 supercell (8n cells, relaxed on its own) must equal the
union of the Bloch spectra of the 8-cell mesh at theta = (2 pi j / n, 0, 0).

python supercell_k.py WPDIR m n
"""
import sys
import numpy as np
import scipy.linalg as sla
sys.path.insert(0, sys.argv[1])
from wpmesh import Mesh, relax                       # noqa: E402
from blochk import Bloch                              # noqa: E402


def cspec(H, J, M):
    Z = sla.null_space(J, rcond=1e-10)
    Hz = Z.conj().T @ H @ Z
    Mz = Z.conj().T @ np.diag(M) @ Z
    return sla.eigh((Hz + Hz.conj().T) / 2, (Mz + Mz.conj().T) / 2, eigvals_only=True)


m, n = int(sys.argv[2]), int(sys.argv[3])
base = Mesh(m)
qb, pb, _ = relax(base, verbose=False)
bl = Bloch(base, qb, pb)
union = []
for j in range(n):
    H, J = bl.mats((2 * np.pi * j / n, 0.0, 0.0))
    union.append(cspec(H.toarray(), J, bl.M))
union = np.sort(np.concatenate(union))

sc = Mesh(m, rep=(n, 1, 1))
qs, ps, res = relax(sc, verbose=False)
d = sc.derivs(qs, ps)
full = cspec(d['H'].toarray(), d['J'][:-1], sc.mass(qs))
full = np.sort(full)
print(f'm={m} n={n}: supercell dofs {sc.ndof}, KKT {res:.1e}; spectra sizes {len(full)} / {len(union)}')
print(f'  max |supercell - union of Bloch sectors| = {np.abs(full - union).max():.2e}')
print(f'  lowest supercell values: {np.array2string(full[:10], precision=7)}')
print(f'  min eigenvalue {full.min():.6e}  (#negative = {(full < 0).sum()})')
