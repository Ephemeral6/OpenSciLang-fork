# float cross-check of the point bounds of fccbnb.box_upper against direct sums (proto.FH)
# the bound is rigorous only for dyadic inputs (here only (1,1,1/2,1/2,1/2)); for decimal inputs
# q = c0 + A x is computed in floating point without outward rounding, so those values are numerical controls
import proto, fccbnb
for x in [(1.2, 1.5, 0.1, 0.2, 0.3), (2.5, 5.0, -0.9, 0.4, 0.1), (1.0, 1.0, 0.5, 0.5, 0.5), (1.3, 1.3, 0.2, 0.5, 0.5)]:
    lab = "rigorous point upper bound:" if x == (1.0, 1.0, 0.5, 0.5, 0.5) else "point bound (numerical control, decimal input):"
    print(x, "direct sum rho=30 (s=3 tail by integral):", "%.9f" % proto.FH(x, rho=30.0)[0],
          " " + lab, "%.9f" % fccbnb.box_upper(x, x)[0])
