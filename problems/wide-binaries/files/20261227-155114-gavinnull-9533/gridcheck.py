"""Rise T(x)/T(0)-1 at grid points with step 0.0005 next to the exact peaks (tests whether a
0.0005 x-grid explains slightly low peak rises).  Uses quad_wb.py."""
from quad_wb import Model, I

for gam, d, xs in ((-0.5, 1.0, (0.0485, 0.049, 0.0495)), (-1.5, 1.0, (0.016, 0.0165)),
                   (-0.5, 1.44, (0.006, 0.0065)), (-1.0, 1.44, (0.002, 0.0025))):
    m = Model(gam, d)
    for x in xs:
        nx, dx = I(gam, d, 0, x) / m.N0, I(gam, 0, 0, x) / m.D0
        print("gam=%5.2f d=%.2f x=%.4f rise=%.5e" % (gam, d, x, (dx - nx) / (1 - dx)))
