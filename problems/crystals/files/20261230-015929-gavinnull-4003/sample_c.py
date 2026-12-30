# float sample (not rigorous): max of R over reduced shapes with c in [cl, ch]
import sys, numpy as np, proto
cl, ch, n = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(5)
best = []
while len(best) < n:
    b = rng.uniform(1, ch); c = rng.uniform(max(b, cl), ch)
    if c < b: continue
    d = rng.uniform(-b / 2, b / 2); e = rng.uniform(0, .5); f = rng.uniform(0, .5)
    if min(1 + b + 2 * (s1 * e + s2 * d + s1 * s2 * f) for s1 in (1, -1) for s2 in (1, -1)) < 0: continue
    x = (b, c, d, e, f)
    best.append((proto.FH(x, rho=10.0)[0], x))
best.sort(reverse=True)
for r, x in best[:5]: print("%.6f" % r, np.round(x, 4))
