"""Pre-registered hold-out test of g_st(N) extrapolations, and the N=16 crossing of M2(pi,pi) and M2(pi,0).
Numbers g_st are copied from roots_16.txt, roots_18.txt, roots_20.txt (same folder)."""
import sys
import numpy as np

g = {16: 0.4078012575, 18: 0.5007296873, 20: 0.4923437879}
print("g_st:", g)
total = abs(g[20] - g[16])
for name, x in (("A: 1/N", lambda N: 1.0 / N), ("B: 1/N^1.5", lambda N: N ** -1.5)):
    a = (g[16] - g[18]) / (x(16) - x(18))
    ginf = g[18] - a * x(18)
    pred = ginf + a * x(20)
    err = pred - g[20]
    print("%s  fit(16,18): g_inf=%.4f a=%.3f  predict N=20 %.4f  measured %.4f  error %+.4f  |error|>%.4f ? %s" % (
        name, ginf, a, pred, g[20], err, total / 2, abs(err) > total / 2))
# informational only (not a test: two points, zero degrees of freedom)
a = (g[16] - g[20]) / (1 / 16 - 1 / 20)
print("info, 1/N line through N=16,20 only: g_inf=%.4f" % (g[20] - a / 20))

if len(sys.argv) > 1 and sys.argv[1] == "cross16":
    from scipy.optimize import brentq
    from clusters import Cluster
    from ed import bond_operator
    cl = Cluster(16)
    r = np.array(cl.sites, float)
    B = cl.sector_ops(8)["B"]
    ops = {(i, j): bond_operator(B, [(i, j)]) for i in range(16) for j in range(i + 1, 16)}

    def diff(x):
        L = min(cl.levels((0, 0), x, 8, 4), key=lambda L: L["E"])
        psi = L["psi"]
        C = np.full((16, 16), 0.75)
        for (i, j), O in ops.items():
            C[i, j] = C[j, i] = np.real(np.vdot(psi, O @ psi))
        M2 = lambda q: np.real(np.exp(1j * r @ q) @ C @ np.exp(-1j * r @ q)) / (16 * 18)
        return M2(np.array([np.pi, np.pi])) - M2(np.array([np.pi, 0.0]))
    print("N=16 M2(pi,pi)=M2(pi,0) at g_x = %.8f" % brentq(diff, 0.6, 0.65, xtol=1e-10))
