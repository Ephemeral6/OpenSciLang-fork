"""Rigorous enclosure of R(FCC) = E3^2/E6 (nearest-neighbour distance 1), hence of the
minimum energy -R/2 of FCC over all scales.  Uses the same Ewald pieces as lat.py on
the zero-width box x = (1, 1, 1/2, 1/2, 1/2):
  F3 <= E3 <= F3 + TAIL3 + eps3,   F6 <= E6 <= F6 + TAIL6 + eps6."""
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
import numpy as np
import lat
from ia import up, dn

x = np.array([[1.0, 1.0, 0.5, 0.5, 0.5]])
r = lat.box_bound(x, np.zeros((1, 5)), 17.222)
TAIL6 = lat.tail_const(6)
F3lo, F3hi = r['F3c'][0][0], r['F3c'][1][0]
F6lo, F6hi = r['F6c'][0][0], r['F6c'][1][0]
eps3 = up(up(lat.C3[1] * r['ri_c'][1][0]) * r['srec'][0])
eps6 = up(up(lat.C6[1] * r['ri_c'][1][0]) * r['srec'][0])
E3 = (F3lo, up(up(F3hi + lat.TAIL3) + eps3))
E6 = (F6lo, up(up(F6hi + TAIL6) + eps6))
Rlo = dn(dn(E3[0] * E3[0]) / E6[1])
Rhi = up(up(E3[1] * E3[1]) / E6[0])


def iv(lo, hi, nd):
    """Decimal interval with nd digits, rounded outward (exact conversion of the floats)."""
    q = Decimal(1).scaleb(-nd)
    return '[%s, %s]' % (Decimal(lo).quantize(q, ROUND_FLOOR), Decimal(hi).quantize(q, ROUND_CEILING))


# -Rhi/2 and -Rlo/2 are exact in binary floating point (division by 2)
print('E3 in', iv(*E3, 12))
print('E6 in', iv(*E6, 12))
print('R(FCC) in', iv(Rlo, Rhi, 10))
print('min energy of FCC in', iv(-Rhi / 2, -Rlo / 2, 10))
