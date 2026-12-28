"""Ripple and step slopes when the pseudo-inverse keeps singular values >= 35
(absolute, Section 3) instead of >= 2.6 % of sigma_max; geometry B."""
import numpy as np
from hts_resolution import build, z

for D in (0.0118, 0.0163):
    M = build(D, 'B')
    U, S, Vt = np.linalg.svd(M, full_matrices=False)
    for lab, k in (('abs>=35', int(np.sum(S >= 35))), ('rel>=2.6%', int(np.sum(S >= 0.026 * S[0])))):
        R = Vt[:k].T @ Vt[:k]
        one = R @ np.ones(z.size)
        x = np.where(z < 255.5, 1.0, 2.0)
        xr = R @ x
        out = []
        for zmax in (200, 300):
            out.append('ripple[0,%d]=%.3f' % (zmax, np.max(np.abs(one[z <= zmax] - 1))))
        for lo, hi in ((20, 300), (20, 350), (20, 511)):
            m = (z >= lo) & (z <= hi)
            out.append('slope[%d,%d] true %.3f rec %.3f /100m' % (
                lo, hi, 100 * np.polyfit(z[m], x[m], 1)[0], 100 * np.polyfit(z[m], xr[m], 1)[0]))
        print('D=%.4f %s kept=%d sigma_k=%.1f smax=%.1f | %s' % (D, lab, k, S[k - 1], S[0], '; '.join(out)))
print('(2.64/1.5)^(4/3) =', round((2.64 / 1.5) ** (4 / 3), 4), ' (2.64/1.5)^(2/3) =', round((2.64 / 1.5) ** (2 / 3), 4))
