"""Mass of a uniform translation in the mesh parametrisation, used to turn the
small-k slopes b of the acoustic branches into shear moduli.

A long transverse wave w = Re(a e^{iqx}) has second variation (per 8-cell
period, volume 8, film area counted once = film tension 1)
    a^* H_q a = 8 C q^2 |a|^2      (C = C44 or C' in film-tension units),
and mass a^* M a = g |a|^2 with g = sum_d M_d (b_d . e)^2 (b_d = dof direction,
e = unit polarisation).  Hence lam = a0 + b q^2 with b = 8 C / g.

python gmass.py WPDIR m [--chain 4,12]
"""
import sys
import numpy as np
sys.path.insert(0, sys.argv[1])
from wpmesh import Mesh, relax              # noqa: E402

m = int(sys.argv[2])
chain = [int(c) for c in sys.argv[sys.argv.index('--chain') + 1].split(',')] if '--chain' in sys.argv else []
prev = None
for c in chain:
    cm = Mesh(c, coarse=prev)
    cq, _, _ = relax(cm, verbose=False)
    prev = (cm, cq)
mesh = Mesh(m, coarse=prev)
q, p, res = relax(mesh, verbose=False)
M = mesh.mass(q)
for e in (np.array([1., 0, 0]), np.array([0, 1., 0]), np.array([0, 0, 1.]),
          np.array([1., 1, 0]) / 2 ** .5, np.array([1., 1, 1]) / 3 ** .5):
    x = np.tile(e, mesh.nv)
    qd = mesh.B.T @ x
    print(f'm={m} chain={chain} e={np.round(e, 3)}  g = {np.dot(M, qd ** 2):.6f}   '
          f'(total film area F = {M.sum() * 0 + mesh.area_vol(q)[0]:.6f})')
