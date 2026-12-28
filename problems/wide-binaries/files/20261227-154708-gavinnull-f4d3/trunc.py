# Truncated thermal (e <= 0.999, renormalised), gamma = -0.5:
# T_trunc(x) = (N_full(x) - N_slice(x)) / (D_full(x) - D_slice(x)),
# full part from cut.py (times 2/pi -> expectation units), slice e in (0.999,1]
# from orbit3d.py output.  Usage: python trunc.py orbit400.out
import re
import sys
import mpmath as mp
from cut import Model

sl = {}
for line in open(sys.argv[1]):
    m = re.match(r"slice gamma=-0.5 x=(\S+) d=(\S+)\s+D_s=(\S+)\s+N_s=(\S+)", line)
    if m:
        sl[(m.group(1), m.group(2))] = (mp.mpf(m.group(3)), mp.mpf(m.group(4)))

for d, x in (("1", "0.05"), ("1.44", "0.0075")):
    mod = Model(-0.5, d, dps=30)
    k = 2 / mp.pi
    Df = lambda y: (mod.D0 - mod.dD(y)) * k
    Nf = lambda y: (mod.N0 - mod.dN(y)) * k
    y = mp.mpf(x)
    D0s, N0s = sl[("0", d)]
    Dxs, Nxs = sl[(x, d)]
    T0 = (Nf(0) - N0s) / (Df(0) - D0s)
    Tx = (Nf(y) - Nxs) / (Df(y) - Dxs)
    print("d=%s x=%s  T_trunc(0)=%s  T_trunc(x)=%s  uplift_trunc=%s  uplift_full=%s" % (
        d, x, mp.nstr(T0, 10), mp.nstr(Tx, 10), mp.nstr(Tx / T0 - 1, 8), mp.nstr(mod.uplift(y), 8)))
