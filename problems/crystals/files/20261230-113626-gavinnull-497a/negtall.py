#!/usr/bin/env python3
"""Negative/positive control for the tall case on the single (a, b, m) box that
contains the relaxed FCC written with a triangular plane P (ABC stacking,
a = b = 0.94337, m = a/2, three gaps about 0.793, W = 17.2204 > 17.22).
With H1 = 0.78 FCC lies in the tall class, so the bound must be >= 17.22."""
import compact3 as C

alo, ahi, blo, bhi = 0.9375, 0.953125, 0.9375, 0.96875
mlo, mhi = 3 * ahi / 8, 4 * ahi / 8
raw = C.build_P_raw(alo, ahi)
P, rm = C.suffix_max(raw), C.RangeMax(raw)
for H1 in (0.78, 1.3):
    W, own, lay, g0, D = C.tall_box(alo, ahi, blo, bhi, mlo, mhi, H1, P, rm)
    print(f"box a,b [{alo},{ahi}]x[{blo},{bhi}] m [{mlo:.6f},{mhi:.6f}] H1={H1}: "
          f"bound {W:.6f} (own {own:.6f}, layers {lay:.6f}, g0 {g0:.6f}); "
          f"{'below' if W < 17.22 else 'NOT below'} 17.22")
