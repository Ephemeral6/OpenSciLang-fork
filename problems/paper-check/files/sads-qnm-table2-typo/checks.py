"""Controls and error injection for the Table 2 check. Run: python -I checks.py"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import brentq
from shoot import g, modes, setup

def root_near(rp, a, b, **kw):
    return brentq(lambda O: g(rp, O, **kw), a, b, xtol=1e-12, rtol=1e-15)

print("== Positive controls ==")
ref = {1000: [1500.004789], 50: [75.0959881, 149.6543652, 226.9561884, 291.7433132],
       100: [150.0479, 299.8263, 450.9458, 595.3691]}
m50 = modes(50, 310)
m100 = modes(100, 620)
m1000 = modes(1000, 1600)
for rp, got in [(1000, m1000), (50, m50), (100, m100)]:
    print(f"r+={rp}: computed {['%.7f' % x for x in got]}")
    print(f"        reference {ref[rp]}  max|diff|={max(abs(x-y) for x,y in zip(got, ref[rp])):.2e}")
print("number of purely imaginary roots found below 620 at r+=100:", len(m100))

print("== Convergence (series order N, matching point delta) for r+=100 first mode ==")
for N, d in [(40, 0.05), (60, 0.05), (40, 0.02), (80, 0.1)]:
    print(f"N={N} delta={d}: {root_near(100, 149, 151, N=N, delta=d):.9f}")

print("== Analytic column, Eq.(24): omega = -i*kappa*(n -/+ 1) ==")
for rp in (50, 100):
    k = setup(rp)[2]
    print(f"r+={rp}: kappa={k:.6f}; multiples 1..4: {[round(j*k, 3) for j in range(1, 5)]}")
k = setup(100)[2]
print("r+=100 relative gap of kappa to true first mode: %.2e (vs printed -150.00479: %.2e)"
      % ((150.0479208-k)/150.0479208, (150.00479-k)/150.00479))

print("== Negative controls ==")
O_true = m100[0]
scale = max(abs(g(100, O_true + d)) for d in (-0.5, 0.5))
print(f"a) residual |g| at true mode {abs(g(100, O_true)):.2e}; at printed 150.00479: "
      f"{abs(g(100, 150.00479)):.2e}; at +/-0.5 reference scale {scale:.2e}")
out = modes(100, 620, s=-1)
print("b) outgoing horizon condition (s=-1) roots below 620:", ['%.4f' % x for x in out])
mp = modes(100.03, 160)
print("c) r+=100.03 (perturbed parameter) first mode: %.7f (shift %.4f)" % (mp[0], mp[0]-O_true))
print("d) criterion: |Om-150.0479|<1e-3:", abs(O_true-150.0479) < 1e-3,
      "; |Om-150.00479|>1e-2:", abs(O_true-150.00479) > 1e-2)
