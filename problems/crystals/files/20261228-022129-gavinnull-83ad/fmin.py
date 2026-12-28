# Floating-point minimum of F(k) on [0.001, 400] (not a proof): grid step 1e-4, then local refinement.
# Usage: python fmin.py file.json [scale_w]
import sys, json
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize_scalar

d = json.load(open(sys.argv[1]))
s = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
R, tau = float(Fr(d["R"])), float(Fr(d["tau"]))
r = np.array([float(Fr(a)) for a, b in d["shells"]]); w = s * np.array([float(Fr(b)) for a, b in d["shells"]])

def F(k):
    k = np.atleast_1d(k)[:, None]
    x = k[:, 0] * R
    return 1 + (w * np.sin(k * r) / (k * r)).sum(1) - tau * R**3 * (np.sin(x) - x * np.cos(x)) / x**3

ks = np.arange(0.001, 400, 1e-4)
vals = np.concatenate([F(ks[i:i + 200000]) for i in range(0, len(ks), 200000)])
idx = np.argsort(vals)[:1]
best = min((minimize_scalar(lambda k: F(k)[0], bracket=(ks[i] - 1e-4, ks[i], ks[i] + 1e-4)) for i in idx), key=lambda o: o.fun)
loc = [i for i in range(1, len(vals) - 1) if vals[i] < vals[i - 1] and vals[i] <= vals[i + 1] and vals[i] < 1e-4]
print(f"{sys.argv[1]} scale {s}: grid min {vals.min():.4e} at k={ks[vals.argmin()]:.4f}; refined min F = {best.fun:.4e} at k={best.x:.5f}; "
      f"local minima below 1e-4: {len(loc)}")
