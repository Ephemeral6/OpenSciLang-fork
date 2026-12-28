import sys; sys.path.insert(0, '.')
import numpy as np
from indep import Gf, Ff
t = 1 / 50
v = [Gf(a, 1.66) - Gf(a, 2.28) - 5 * t * t * 2 * Ff(3, a, 2.28) for a in np.linspace(0.96, 0.99, 301)]
print('St1 margin G(1.66)-G(2.28)-5t^2T(2.28) over 301 a in [0.96,0.99]: min %.10e max %.10e' % (min(v), max(v)))
