"""Where does a certificate nearly touch the potential?  Local minima of V(|y|) - H(|y|/s), y = s r, from the exact
polynomial Q (arb evaluation, 300 bits), compared with the distances a|p| of the optimal triangular lattice.
Diagnostic only, not part of any proof.  usage: contacts2d.py CERT.json"""
import sys, json, math
from flint import arb, ctx, fmpq
import cert2d

ctx.prec = 300
cert = json.load(open(sys.argv[1]))
s, q, H, H0, Q = cert2d.build(cert)
sf = float(s)
cs = [arb(fmpq(c)) for c in Q.coeffs()]
def gap(y):  # V(y) - H(y/s)
    r = y / sf; x = arb(1) / (1 + arb(r) ** 2).sqrt()
    v = arb(0)
    for c in reversed(cs):
        v = v * x + c
    return float((v / (1 - x * x) ** 6).mid())
ys = [0.85 + i * 0.0005 for i in range(int((6.2 - 0.85) / 0.0005))]
g = [gap(y) for y in ys]
a = 0.990193636287
lat = sorted({math.sqrt(m * m + m * n + n * n) for m in range(-8, 9) for n in range(-8, 9) if 0 < m * m + m * n + n * n <= 40})
print("lattice distances a|p| (y <= 6.2):", [round(a * d, 4) for d in lat if a * d <= 6.2])
print("local minima of V(y) - H(y/s) with value < 1e-3:")
for i in range(1, len(g) - 1):
    if g[i] <= g[i - 1] and g[i] <= g[i + 1] and g[i] < 1e-3:
        near = min(lat, key=lambda d: abs(a * d - ys[i]))
        print(f"  y = {ys[i]:.4f}   V - H = {g[i]:.3e}   nearest a|p| = {a * near:.4f}")
