"""Per-batch counts of u>1 / u>1.2 events with g below the exact peak positions
(rounded to the nearest 1e-4 histogram bin edge).
Usage: python count_events.py mc.npz [mc2.npz]"""
import sys
import numpy as np

for f in sys.argv[1:]:
    H = np.load(f)["H"]
    C = H[:, 1]  # gamma=-1: weight 1, so sums are counts
    for j, lab in ((1, "u>1"), (2, "u>1.2")):
        for iq in ((90, 164) if j == 1 else (2, 7, 22, 64)):
            c = C[:, j, :iq].sum(1)
            print(f, lab, "g<%.4f" % (iq * 1e-4), "total", int(c.sum()), "per-batch", c.astype(int).tolist())
