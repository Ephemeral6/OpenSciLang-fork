# Independent check: (R1+R2)*I == R1*I + R2*I over R1,R2,I in 0..255,
# maximum value, bit width, modular widths, a negative control, and the
# rounding claim (round after summing vs. summing rounded values).
import math
import numpy as np
from fractions import Fraction

N = 256
r = np.arange(N, dtype=np.int64)
R1 = r[:, None, None]
R2 = r[None, :, None]
I = r[None, None, :]

series = (R1 + R2) * I          # sum resistances, then voltage drop
split = R1 * I + R2 * I         # two drops, then add
mismatch = int(np.count_nonzero(series != split))
print("triples:", series.size)
print("mismatches (exact int64):", mismatch)
vmax = int(series.max())
print("max value:", vmax, "at", np.unravel_index(int(series.argmax()), series.shape))
print("bits needed for max:", vmax.bit_length(), "| 2^16 =", 2**16, "2^17 =", 2**17)
print("max R1+R2:", int((R1 + R2).max()), "bits", int((R1 + R2).max()).bit_length())
print("max R1*I:", int((R1 * I).max()), "bits", int((R1 * I).max()).bit_length())
print("triples with value >= 2^16:", int(np.count_nonzero(series >= 2**16)))

# fixed-width (modular) arithmetic: both paths agree mod 2^k, but are only
# exact when k >= 17
for k in (16, 17):
    m = (1 << k) - 1
    s_k = (((R1 + R2) & m) * I) & m
    p_k = (((R1 * I) & m) + ((R2 * I) & m)) & m
    print(f"width {k}: path mismatches {int(np.count_nonzero(s_k != p_k))}, "
          f"wrong vs exact {int(np.count_nonzero(s_k != series))}")

# negative control: replace R2 by R1 in the split path
mutant = R1 * I + R1 * I
print("negative control (R2->R1) mismatches:", int(np.count_nonzero(series != mutant)))

# rounding claim: for real R1,R2 >= 0, |round(R1+R2)-(R1+R2)| <= |round(R1)+round(R2)-(R1+R2)|
rng = np.random.default_rng(20261227)
a = rng.uniform(0, 255, 10**7)
b = rng.uniform(0, 255, 10**7)
s = a + b
for name, f in (("rint(half-even)", np.rint), ("floor", np.floor), ("ceil", np.ceil),
                ("half-up", lambda x: np.floor(x + 0.5))):
    e_sum = np.abs(f(s) - s)
    e_each = np.abs(f(a) + f(b) - s)
    viol = int(np.count_nonzero(e_sum > e_each + 1e-9))
    strict = int(np.count_nonzero(e_sum < e_each - 1e-9))
    print(f"rounding {name}: violations {viol}, strictly better {strict} of {s.size}, "
          f"max err sum-first {e_sum.max():.4f}, each-first {e_each.max():.4f}")

# exact rational grid with ties (step 1/4) for round-half-up
viol = 0
grid = [Fraction(k, 4) for k in range(0, 41)]
hu = lambda x: math.floor(x + Fraction(1, 2))
for x in grid:
    for y in grid:
        if abs(hu(x + y) - (x + y)) > abs(hu(x) + hu(y) - (x + y)):
            viol += 1
print("exact quarter grid half-up violations:", viol, "of", len(grid) ** 2)
x, y = Fraction(2, 5), Fraction(2, 5)
print("example 0.4+0.4: sum-first err", abs(hu(x + y) - (x + y)),
      "each-first err", abs(hu(x) + hu(y) - (x + y)))
