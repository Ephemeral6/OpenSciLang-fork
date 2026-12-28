"""Compare M+M*1 (constant input) with values read by eye from Fig. 9 (black curve,
divided by the BLS value 4.0e-14). Geometry B, D = 1.18 cm (fits Fig. 6 at z = 0)."""
import numpy as np
from hts_resolution import build, z

M = build(0.0118, 'B')
U, S, Vt = np.linalg.svd(M, full_matrices=False)
print('singular values / smax:', np.round(S[:14] / S[0], 4))
zr = np.array([0, 35, 70, 100, 120, 140, 160, 175, 195, 210, 245, 275, 300, 310, 355, 400])
fig9 = np.array([.37, .465, .355, .435, .375, .425, .385, .42, .38, .425, .35, .445, .38, .345, .535, .25]) / 0.40
idx = np.searchsorted(z, zr)
print('z      ', zr)
print('Fig9   ', np.round(fig9, 2))
for k in (4, 5, 6, 7, 8, 9, 10, 11, 12):
    R = Vt[:k].T @ Vt[:k]
    one = R @ np.ones(z.size)
    m3 = z <= 300
    print('k=%2d thr=%.4f max|dev|[0,300]=%.3f  ' % (k, S[k - 1] / S[0], np.max(np.abs(one[m3] - 1))),
          np.round(one[idx], 2))
