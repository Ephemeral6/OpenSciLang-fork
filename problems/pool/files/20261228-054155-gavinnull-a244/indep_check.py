# Independent check of legacy-bf91c0143051 (written without running the record's script).
# Kernel semantics from kernel/src/lib.rt @ dea53ea7: series = r1 as u16 + r2 as u16,
# voltage = (i as u32) * (r as u32), circuit = voltage(i, series(r1, r2)); inputs u8.
import math
import numpy as np
from math import gcd

i = np.arange(256, dtype=np.uint64)[:, None, None]
r1 = np.arange(256, dtype=np.uint64)[None, :, None]
r2 = np.arange(256, dtype=np.uint64)[None, None, :]

# Kernel replica with explicit machine-width wrap; spec on unbounded integers.
ser = (r1 + r2) & np.uint64(0xFFFF)
K = (i * ser) & np.uint64(0xFFFFFFFF)
S = i * (r1 + r2)
print("K==S on all 256^3:", bool((K == S).all()), " max K:", int(K.max()))

# Parallel (actual topology): V = i*r1*r2/(r1+r2), 0 ohm branch -> 0 V.
# Compare as rationals: series == parallel  <=>  i*(r1+r2)^2 == i*r1*r2  (s>0); s==0 -> both 0.
s = r1 + r2
num = i * r1 * r2                      # parallel numerator, denominator s
eq = np.where(s == 0, True, S * s == num)
eq = np.broadcast_to(eq, (256, 256, 256))
print("series==parallel count:", int(eq.sum()))
n_i0 = 256 * 256
n_r00 = 255
print("  expected i=0 + (r1=r2=0, i>0):", n_i0 + n_r00)
# Integer-valued parallel voltage: s | i*r1*r2 (s==0 -> 0 V, integer)
sb = np.broadcast_to(s, (256, 256, 256))
nb = np.broadcast_to(num, (256, 256, 256))
safe = np.where(sb == 0, 1, sb)
intg = (nb % safe == 0)
print("parallel voltage integer count:", int(intg.sum()))

# Cross-check integer count by a pure-Python formula: for fixed (r1,r2), s>0,
# s | i*p  <=>  (s/gcd(s,p)) | i ; number of i in 0..255 = floor(255/m)+1.
tot = 0
for a in range(256):
    for b in range(256):
        if a + b == 0:
            tot += 256
            continue
        m = (a + b) // gcd(a + b, a * b)
        tot += 255 // m + 1
print("integer count (gcd formula):", tot)

# Example 1 and control
from fractions import Fraction as F
def par(i, a, b):
    return F(0) if a == 0 or b == 0 else F(i * a * b, a + b)
for t in [(1, 1, 0), (1, 2, 2)]:
    print("ex", t, "K=S=", t[0] * (t[1] + t[2]), "P=", par(*t))

# Example 2: current 1 A from b to a through 1 ohm -> Vb - Va = +1 V, Va - Vb = -1 V
print("ex2 kernel voltage(1,1)=", 1 * 1, "Va-Vb=", -1 * 1, " -1 in u8 range?", 0 <= -1 <= 255)

# Example 3: Shockley V = n Vt ln(I/Is + 1)
Is, n, Vt = 1e-12, 1.0, 0.025852
V = lambda I: n * Vt * math.log1p(I / Is)
v1, v2 = V(1.0), V(2.0)
print("ex3 V(1A)=%.6f chord R=%.6f lin V(2A)=%.6f shockley V(2A)=%.6f ratio=%.4f" % (v1, v1, 2 * v1, v2, 2 * v1 / v2))
print("ex3 I(-1V)=%.6e A ; linear I(-1V)=%.4f A" % (Is * math.expm1(-1.0 / (n * Vt)), -1.0 / v1))
# Sensitivity: thermal voltage at 300 K
kB, q = 1.380649e-23, 1.602176634e-19
print("ex3 Vt(300K)=%.6f V" % (kB * 300 / q))

# Example 4: ideal source E=1 V across r1=r2=0: E = I*(0+0) has no solution I.
outs = sorted({int(x) for x in K[:, 0, 0]})
print("ex4 circuit(i,0,0) outputs over all i:", outs)