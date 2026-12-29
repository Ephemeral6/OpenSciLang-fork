"""Analyze the labels on the off-diagonal profile components."""
import itertools
from pathlib import Path
import sys

import numpy as np

from moments import LABEL, profile, save


def test(C, v, order):
    """3x3 correlation determinant and all three 2x2 principal minors."""
    norm = np.sqrt(v[:,[0,0,1]] * v[:,[1,2,2]])
    a,b,c = (C[:,order]/norm).T
    high = np.maximum.reduce([abs(a), abs(b), abs(c)])
    base = 1 - a*a - b*b - c*c
    det = base + 2*a*b*c
    # Congruence by axis signs preserves the determinant. Independent
    # sign choices can also change the sign of the triple product.
    alt = base + 2*abs(a*b*c)
    return high, det, alt


def run(raw, out):
    rows = []
    for re in LABEL:
        p, mu, T, win, j = profile(raw, re)
        v, C = p[:,3:6], p[:,6:]
        s0 = np.arange(len(v)) > 0
        # Drop the wall, whose product normalizers are numerically zero.
        v, C, window = v[s0], C[s0], win[s0]
        for order in itertools.permutations(range(3)):
            high, det, alt = test(C, v, order)
            for label, use in [("nonwall",slice(None)), ("window",window)]:
                bad = high[use] > 1+1e-10
                dd = det[use] < -1e-10
                aa = alt[use] < -1e-10
                rows.append(dict(Reb=re, rows=label, rt_rz_tz="".join(str(7+k) for k in order),
                                 n=len(bad), pair_fail=int(bad.sum()), psd_fail=int((bad|dd).sum()),
                                 best_sign_fail=int((bad|aa).sum()),
                                 max_abs_corr=high[use].max(), det_min=det[use].min(),
                                 det_max=det[use].max(), best_sign_det_max=alt[use].max(),
                                 max_abs_relative_col7_to5=max(abs(C[use,0]/v[use,1]-1))))
    save(out,"assignments",rows)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
