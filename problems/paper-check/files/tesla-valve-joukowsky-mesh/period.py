"""Rough oscillation period from Figure 8 upper envelopes (low confidence; curves overlap).
Run: python -I period.py fig8.png"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from digitize import load, gridlines, calib, mask
img = load(sys.argv[1]); rows, cols = gridlines(img); py, px = calib(rows, cols)
for which, tmax in (('orange', 0.6), ('blue', 1.0)):
    m = mask(img, which)
    c0, c1 = int(cols[0]) + 2, int((tmax - px[1]) / px[0])
    top = np.array([np.nonzero(m[:, c])[0].min() if m[:, c].any() else 10**6 for c in range(c0, c1)])
    p = np.polyval(py, top)
    pk = [i for i in range(2, len(p) - 2) if p[i] > 5.3 and p[i] >= p[i-2:i+3].max() and p[i] > p[i-1] - 1e-9]
    # merge plateaus
    merged = []
    for i in pk:
        if merged and i - merged[-1][-1] <= 3: merged[-1].append(i)
        else: merged.append([i])
    t = np.array([np.polyval(px, c0 + np.mean(g)) for g in merged])
    d = np.diff(t)
    print(f"{which}: {len(t)} envelope peaks before {tmax} s; spacings median {np.median(d):.4f} s, "
          f"range {d.min():.4f}-{d.max():.4f} s; peaks {np.round(t,3).tolist()}")
