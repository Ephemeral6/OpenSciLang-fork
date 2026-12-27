"""Unrounded T(0) of the trapezoid grid used in 1b15's quadrature column (400 points on
[1e-6,0.02], 2000 on [0.02,2], duplicate dropped) vs adaptive quadrature.  Uses quad_wb.py."""
import numpy as np
from quad_wb import K, Model

gg = np.concatenate([np.linspace(1e-6, 0.02, 400), np.linspace(0.02, 2, 2000)[1:]])
Kv = {d: np.array([K(t + d) for t in gg]) for d in (0.0, 1.0, 1.44)}
for gam in (-0.5, -1.0, -1.5, -2.0):
    w = gg ** (0.5 - gam)
    den = np.trapezoid(w * Kv[0.0], gg)
    for d in (1.0, 1.44):
        tr = np.trapezoid(w * Kv[d], gg) / den
        m = Model(gam, d)
        ex = m.N0 / m.D0
        print("gam=%5.2f d=%.2f exact=%.13f trapz=%.13f rel=%+.3e  %.6f/%.6f" % (
            gam, d, ex, tr, tr / ex - 1, ex, tr))
