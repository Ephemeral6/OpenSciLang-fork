"""Extra probes of Eq. (1) (Edelman, Fractal Fract. 2025, 9, 231), G_K(x) = x - K x (1 - x), x0 = 0.3.
Same direct O(N^2) iteration as check_period2.py."""
import math

import numpy as np


def iterate(a, h, K, x0, N):
    Uk = np.exp([math.lgamma(k + a - 1) - math.lgamma(k) for k in range(1, N + 1)])
    c = h ** a / math.gamma(a)
    x = np.empty(N + 1); g = np.empty(N + 1)
    x[0] = x0; g[0] = c * (x0 - K * x0 * (1 - x0))
    for m in range(1, N + 1):
        x[m] = x0 - np.dot(g[:m], Uk[m - 1::-1][:m])
        g[m] = c * (x[m] - K * x[m] * (1 - x[m]))
    return x


Kb = 1 + math.sqrt(2)
for dK, N in ((-0.10, 4000), (0.10, 4000), (0.03, 16000)):
    K = Kb + dK
    s = (math.sqrt(2) + K - 1) / K
    dd = s * (K - 1 - math.sqrt(2)) / K
    x = iterate(0.5, 1.0, K, 0.3, N)
    cps = [n for n in (1000, 2000, 4000, 8000, 16000) if n <= N]
    amps = [abs(x[n] - x[n - 1]) for n in cps]
    print("alpha=0.5 h=1 K=Kbif%+.2f |x_n-x_{n-1}| at %s: %s  d_pred=%.6f  exponent(2000->4000)=%.3f"
          % (dK, cps, " ".join("%.3e" % v for v in amps), math.sqrt(dd) if dd > 0 else 0.0,
             math.log(amps[2] / amps[1]) / math.log(2)))
for K in (1.9, 2.1, 2.25):
    x = iterate(0.5, 2.0, K, 0.3, 8000)
    print("alpha=0.5 h=2 K=%.2f |x_n-x_{n-1}| at n=1000,4000,8000: %s  x_7999=%.6f x_8000=%.6f"
          % (K, " ".join("%.3e" % abs(x[n] - x[n - 1]) for n in (1000, 4000, 8000)), x[7999], x[8000]))
