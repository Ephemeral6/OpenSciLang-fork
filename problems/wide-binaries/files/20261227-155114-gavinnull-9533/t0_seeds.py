"""Untruncated fractions T_d(0) from several mc_wb.py runs, 7 digits, batch SE.
Usage: python t0_seeds.py run1.npz [run2.npz ...]"""
import sys
import numpy as np

EXACT = {(0, 1): 0.0861017, (1, 1): 0.0664411, (2, 1): 0.0496382, (3, 1): 0.0364463,
         (0, 2): 0.0138815, (1, 2): 0.0081110, (2, 2): 0.0045759, (3, 2): 0.0025323}
Hs = [np.load(f)["H"].sum(-1) for f in sys.argv[1:]]  # (batch, gamma, 3)
for k, gam in enumerate((-0.5, -1.0, -1.5, -2.0)):
    for j, lab in ((1, "u>1"), (2, "u>1.2")):
        parts = []
        for H in Hs + [np.concatenate(Hs)]:
            tb = H[:, k, j] / H[:, k, 0]
            T = H[:, k, j].sum() / H[:, k, 0].sum()
            se = tb.std(ddof=1) / np.sqrt(len(tb))
            parts.append("%.7f+-%.7f (z=%+.2f)" % (T, se, (T - EXACT[(k, j)]) / se))
        print("gam=%5.2f %-5s exact %.7f | " % (gam, lab, EXACT[(k, j)]) + " | ".join(parts))
