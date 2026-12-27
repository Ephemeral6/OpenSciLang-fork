"""Summarise mc_wb.py output. Usage: python analyze_mc.py mc.npz"""
import sys
import numpy as np

QPEAK = {(-0.5, 0): 0.049039, (-1.0, 0): 0.029018, (-1.5, 0): 0.016360, (-2.0, 0): 0.008954,
         (-0.5, 1): 0.006386, (-1.0, 1): 0.002220, (-1.5, 1): 0.000718, (-2.0, 1): 0.000222}
GAMS = (-0.5, -1.0, -1.5, -2.0)
z = np.load(sys.argv[1])
H = z["H"]  # (batch, gamma, {all,u>1,u>1.2}, 20000)
nb = H.shape[0]
print("batches", nb, "meta", z["meta"], "max(u^2-(2-g))", float(z["maxviol"]))
print("controls: face-on min/max u, 4x mass u, uniform-E u>1, time-weighted u>1:", z["ctl"])
rc = lambda a: np.cumsum(a[..., ::-1], axis=-1)[..., ::-1]  # sum over bins >= index
x = np.arange(20000) * 1e-4
for k, gam in enumerate(GAMS):
    for j, lab in ((1, "u>1"), (2, "u>1.2")):
        Nb, Db = rc(H[:, k, j]), rc(H[:, k, 0])
        N, D = Nb.sum(0), Db.sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            T = N / D
            Tb = Nb / Db
        T0, se0 = T[0], Tb[:, 0].std(ddof=1) / np.sqrt(nb)
        Rb = Tb / Tb[:, :1]
        lim = 4000 if j == 1 else 1000
        Rm = T[:lim] / T0
        i = int(np.argmax(Rm))
        xq = QPEAK[(gam, j - 1)]
        iq = int(round(xq / 1e-4))
        riseq = Rm[iq] - 1
        seq = Rb[:, iq].std(ddof=1) / np.sqrt(nb)
        after = np.nonzero(Rm[i:] < 1)[0]
        xr = x[i + after[0]] if len(after) else np.nan
        line = ("gam=%5.2f %-5s T0=%.6f+-%.6f  argmax x=%.4f max rise=%.4e  rise at quad peak x=%.4f: %.4e+-%.2e  return x=%.4f"
                % (gam, lab, T0, se0, x[i], Rm[i] - 1, xq, riseq, seq, xr))
        if j == 1:
            i5 = 5000
            line += "  T(0.5)=%.5f+-%.5f" % (T[i5], Tb[:, i5].std(ddof=1) / np.sqrt(nb))
        else:
            nz = np.nonzero(H[:, k, 2].sum(0) > 0)[0]
            line += "  last nonzero u>1.2 bin starts at g=%.4f (first empty bin from %.4f)" % (x[nz[-1]], x[nz[-1]] + 1e-4)
        print(line)
# conditional fractions from gamma=-1 (weight 1 = counts), windows +-0.002
C = H[:, 1].sum(0)
print("P(u>1|g) in g0+-0.002 (counts):")
for g0 in (0.05, 0.2, 0.5, 0.8, 0.95):
    a, b = int(round((g0 - 0.002) / 1e-4)), int(round((g0 + 0.002) / 1e-4))
    n, m = C[0, a:b].sum(), C[1, a:b].sum()
    p = m / n
    print("  g=%.2f p=%.5f+-%.5f (n=%d)" % (g0, p, np.sqrt(p * (1 - p) / n), n))
# step-h counterexample gamma=-1
i1, i1000 = 10, 10000
num = 0.001 * C[1, i1:i1000].sum()
den = 0.001 * C[0, i1:i1000].sum() + C[0, i1000:].sum()
s1 = num / den
s2 = C[1, 20:].sum() / C[0, 20:].sum()
print("step h: s=1 %.6f  s=2 %.6f  ratio %.1f" % (s1, s2, s2 / s1))
# median gamma=-0.5 from 2D hist (g width 0.005, u width 0.001)
H2 = z["H2"]
ue = np.arange(1416) * 1e-3


def med(h):
    c = np.cumsum(h) / h.sum()
    i = np.searchsorted(c, 0.5)
    c0 = c[i - 1] if i > 0 else 0.0
    return ue[i] + (0.5 - c0) / (c[i] - c0) * 1e-3


cum = np.cumsum(H2[::-1], axis=0)[::-1]
meds = np.array([med(cum[i]) for i in range(120)])
H2b = z["H2b"]
cb = np.cumsum(H2b[:, ::-1], axis=1)[:, ::-1]
mb = np.array([[med(cb[b, i]) for i in (0, 49)] for b in range(nb)])
i = int(np.argmax(meds))
print("median gamma=-0.5: x=0 %.5f+-%.5f ; max %.5f at x=%.3f ; rise %.3f%% ; at x=0.245 %.5f+-%.5f"
      % (meds[0], mb[:, 0].std(ddof=1) / np.sqrt(nb), meds[i], i * 0.005, 100 * (meds[i] / meds[0] - 1),
         meds[49], mb[:, 1].std(ddof=1) / np.sqrt(nb)))
print("  medians at x=0,0.05,...,0.55:", " ".join("%.5f" % m for m in meds[:120:10]))
