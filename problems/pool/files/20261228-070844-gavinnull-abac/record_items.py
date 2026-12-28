# Own re-evaluation (written independently, not the record's audit.py) of the record's
# E_c, E_alt = E_c - 10u^2/(0.01+u^2), u = max(0, eps-0.10), and Table-1 unloading fit E_u.
from mpmath import mp, mpf, exp
mp.dps = 30
Ec = lambda e: 149 + 53*exp(-mpf('68.39')*e)
Eu = lambda e: mpf('135.5') + mpf('66.5')*exp(-mpf('42.59')*e)
ded = lambda e: 10*max(0, e-mpf('0.10'))**2/(mpf('0.01')+max(0, e-mpf('0.10'))**2)
Ealt = lambda e: Ec(e) - ded(e)
for e in ('0.005','0.10','0.15','0.20'):
    e = mpf(e); print('eps', e, 'Ec', mp.nstr(Ec(e),12), 'Ealt', mp.nstr(Ealt(e),12), 'gap', mp.nstr(Ec(e)-Ealt(e),12), 'Eu', mp.nstr(Eu(e),12))
# C1 at 0.10: one-sided derivative of deduction
h = mpf('1e-12'); print('right slope of deduction at 0.10:', mp.nstr((ded(mpf('0.10')+h)-ded(mpf('0.10')))/h, 5))
# monotonicity / positivity on fine grid [0,0.2] and [0,10]
import numpy as np
for hi in (0.2, 10.0):
    g = np.linspace(0, hi, 200001); v = np.array([float(Ealt(mpf(x))) for x in g[::20]])
    print('hi', hi, 'Ealt min', v.min(), 'strictly decreasing', bool(np.all(np.diff(v) < 0)))
print('Ealt(1e6) ->', mp.nstr(Ealt(mpf(10)**6), 10))
