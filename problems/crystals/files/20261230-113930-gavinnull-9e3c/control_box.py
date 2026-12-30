"""Float control for bf_cert.py: sigma_hat, tau_hat (direct SVD, searchN.sig_tau)
at all 2^12 vertices of B_F (m in [0, dm]) and 20000 random interior points."""
import itertools, numpy as np
import search3, searchN
search3.load_box()
X0, D = search3.X0, search3.DELTA
lo = X0 - D; hi = X0 + D
lo[2] = 0.0
best = [0, 0]
for v in itertools.product((0, 1), repeat=12):
    x = np.where(np.array(v) == 1, hi, lo)
    s, t = searchN.sig_tau(x)
    best = [max(best[0], s), max(best[1], t)]
rng = np.random.default_rng(1)
for _ in range(20000):
    x = lo + (hi - lo) * rng.random(12)
    s, t = searchN.sig_tau(x)
    best = [max(best[0], s), max(best[1], t)]
print('max sigma_hat over vertices+samples = %.6f (certified bound 0.045593); max tau_hat = %.6f (certified bound 0.032524)' % tuple(best))
