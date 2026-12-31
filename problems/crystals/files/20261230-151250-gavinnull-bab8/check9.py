"""float numerics: evaluate a configuration with 9e3c's own lay3/search3/searchN (sig_tau, energy)."""
import sys, numpy as np
sys.path.insert(0, sys.argv[1])
import searchN, search3
L = [float(v) for v in sys.argv[2:8]]; f1 = np.array([float(v) for v in sys.argv[8:11]]); f2 = np.array([float(v) for v in sys.argv[11:14]])
a, b, m, s1, s2, H = L
s = np.array([s1, s2])
f3 = -f1 - f2; f3[2] += 1
ps = []
for f in (f1, f2, f3):
    p = f[:2] + f[2] * s
    ps.append(p % 1.0)
h = [f1[2] * H, f2[2] * H, f3[2] * H]
x = np.r_[a, b, m, h, np.ravel(ps)]
# keep the unreduced sum so that w matches s + (1,1): shift p3 by the integer needed
tot = np.sum(ps, 0)
x[10:12] += (s + 1) - tot
print('x =', np.array2string(x, precision=6, max_line_width=300))
e, ms, mb = search3.energy(x)
print('9e3c energy -2E = %.7f  minsep %.5f  n3min %.5f (b=%.5f)' % (e, ms, mb, b))
print('9e3c sig_tau =', searchN.sig_tau(x), ' nf_depth =', searchN.nf_depth(x))
