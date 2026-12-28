# P(u > 1.2) just below / at / above x = 0.56 for gamma = -1 (cut.py model).
# Analytically u^2 <= 2S - g <= 2 - x, so it must vanish for x >= 0.56.
import mpmath as mp
from cut import Model

m = Model(-1, mp.mpf("1.44"))
for x in ("0.5599", "0.56", "0.5601"):
    print("T_{1.44}(%s) g=-1" % x, mp.nstr(m.T(mp.mpf(x)), 8))
