# Recompute the record's worked examples with my own implementation (swi_check.py functions re-declared).
from fractions import Fraction as F
import math
def swi_norm(x):
    lo, hi = min(x), max(x); return [(v - lo) / (hi - lo) for v in x]
def expf(ms, q):
    s, K = [ms[0]], [1]
    for n in range(1, len(ms)):
        k = K[-1] / (K[-1] + q[n]); K.append(k); s.append(s[-1] + k * (ms[n] - s[-1]))
    return s, K
th = [F(x, 100) for x in (25, 31, 22, 28, 35, 27, 24)]
print("Eq1 example:", (10*F(30,100)+10*F(28,100)+10*F(26,100)+20*F(22,100)+20*F(20,100))/70)
sm5_100 = (100*F(3,10) - 5*F(1,5))/95
print("Eq3 example:", (5*F(1,5) + 65*sm5_100)/70, float((5*F(1,5) + 65*sm5_100)/70))
ms = swi_norm(th); print("SWI:", [str(v) for v in ms])
print("SWI(th-0.021)==, SWI(0.8th+0.03)==:", swi_norm([x-F(21,1000) for x in th])==ms, swi_norm([F(4,5)*x+F(3,100) for x in th])==ms)
_, K = expf(ms, [0]+[F(1,2)]*6); print("K q=1/2:", [str(k) for k in K])
t = [0,1,2,5,6,7,8]; _, K = expf(ms, [0]+[F(1,2)**(t[i]-t[i-1]) for i in range(1,7)]); print("K irregular:", [str(k) for k in K])
q = math.exp(-1/3.5); print("T=3.5: q=%.6f 1-q=%.6f" % (q, 1-q))
s, K = expf([float(v) for v in ms], [0]+[q]*6)
print("K:", [round(k,6) for k in K]); print("SWI_m:", [round(v,6) for v in s])
for T in (1.5, 3.5, 12.5, 20.0):
    s, _ = expf([float(v) for v in ms], [0]+[math.exp(-1/T)]*6)
    print("T=%s TV=%.6f" % (T, sum(abs(s[i]-s[i-1]) for i in range(1,7))))
