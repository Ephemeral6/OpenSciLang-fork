"""Checks added after review.
(1) Bloch ratio is invariant under p -> p + G once the continuum tail is zone-reduced.
(2) Sharp r_c = 28 energy with tail rho*int_rc V: complete lattice versus the index box
    |i|,|j|,|k| <= int(rc/min(a,2h)) + 2 = 30 (the box used by the record under review)."""
import sys
import numpy as np
sys.path.insert(0, '.')
import hcpv as H

aw, hw = 0.971273859360120079, 0.792930158304216437
hm = H.Harm(aw, hw)
b3 = hm.Brec[2]
for k in (3e-4, 1e-3):
    p = b3 - np.array([0, 0, k])
    Q, G = hm.QG(p)
    u = np.concatenate([[1, 0, 0], [-1, 0, 0]]).astype(complex)
    print(f'p = b3 - {k:g} e_z: min Q/G {hm.ratio(p)[0]:.6f}; p = -{k:g} e_z: {hm.ratio([0, 0, -k])[0]:.6f}; '
          f'Rayleigh U_A=e_x, U_B=-e_x at b3 - {k:g} e_z: {np.real(u.conj() @ Q @ u / (u.conj() @ G @ u)):.6f}')
    Qo, Go = hm.QG([0, 0, -k]); uo = np.concatenate([[1, 0, 0], [1, 0, 0]]).astype(complex)
    print(f'   same mode as U_A=U_B=e_x at -{k:g} e_z: {np.real(uo.conj() @ Qo @ uo / (uo.conj() @ Go @ uo)):.6f}')


def e28(a, h, box):
    A, B = H.cell(a, h); rc = 28.0
    nz = int(rc / (2 * h)) + 2
    n = box if box else int(2 * rc / (np.sqrt(3) * a)) + 2
    i = np.arange(-n, n + 1); k = np.arange(-max(nz, box), max(nz, box) + 1)
    I, J, K = np.meshgrid(i, i, k, indexing='ij')
    L = np.stack([I.ravel(), J.ravel(), K.ravel()], 1) @ A
    tot, cnt = 0.0, 0
    for t in (0, 1):
        r = np.linalg.norm(L + B[t], axis=1); r = r[(r > 1e-9) & (r < rc)]
        tot += np.sum(H.V(r)); cnt += len(r)
    rho = 2 / (np.sqrt(3) * a * a * h)
    return 0.5 * tot + 0.5 * rho * 4 * np.pi * (rc**-9 / 9 - 2 * rc**-3 / 3), cnt


nbox = int(28.0 / min(aw, 2 * hw)) + 2
eb, cb = e28(aw, hw, nbox); ef, cf = e28(aw, hw, 0)
print(f'r_c=28 sharp + continuum tail at lj-hcp-waves a,h: box +-{nbox}: e = {eb:.10f} ({cb} bonds from one site); '
      f'complete: e = {ef:.10f} ({cf} bonds); difference {ef - eb:.3e}; bonds missing {cf - cb}')
