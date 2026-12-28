# Second pass, written after reading the record: re-derive its secondary
# numbers (u16/u8 wrap first counterexamples and counts, third-resistor
# narrowing mod 256, rounding grid, 255.4 ohm example) without its script.
import numpy as np
from fractions import Fraction as F
from math import floor

N = 256
r = np.arange(N, dtype=np.int64)
i = r[:, None, None]; a = r[None, :, None]; b = r[None, None, :]  # order (i, r1, r2)
s = i * (a + b)


def first_and_count(bad):
    idx = np.argwhere(bad)  # row-major = lexicographic (i, r1, r2)
    return (tuple(int(v) for v in idx[0]) if len(idx) else None), int(bad.sum())


w16 = (i * a + i * b) % 65536
f, c = first_and_count(w16 != s)
print("u16 wrap of drop sum: first", f, "true", int(s[f]), "got", int(w16[f]), "count", c)
w8 = (i * a) % 256 + (i * b) % 256
f, c = first_and_count(w8 != s)
print("u8 wrap of each drop: first", f, "true", int(s[f]), "got", int(w8[f]), "count", c)

A, B = np.meshgrid(r, r, indexing="ij")
wrap = (A + B) >= 256
print("pairs with r1+r2>=256:", int(wrap.sum()),
      "first", tuple(int(v) for v in np.argwhere(wrap)[0]))
print("chain example 200,100,10:", 200 + 100 + 10, (200 + 100) % 256 + 10,
      "at 2 A:", 2 * 310, 2 * ((200 + 100) % 256 + 10))

rnd = lambda x: floor(x + F(1, 2))  # nearest, ties up
grid = [F(k, 20) for k in range(201)]
better_sum = better_each = tie = differ = differ_tie = 0
for x in grid:
    for y in grid:
        ea = abs(rnd(x + y) - (x + y)); eb = abs(rnd(x) + rnd(y) - (x + y))
        better_sum += ea < eb; better_each += eb < ea; tie += ea == eb
        if rnd(x + y) != rnd(x) + rnd(y):
            differ += 1; differ_tie += ea == eb
print("grid [0,10] step 0.05:", len(grid) ** 2, "sum-first better", better_sum,
      "each-first better", better_each, "tie", tie, "differ", differ, "differ&tie", differ_tie)
x = F(2554, 10)
print("255.4+255.4: round-each", 2 * rnd(x), "round-sum", rnd(2 * x),
      "at 255 A:", 255 * 2 * rnd(x), 255 * rnd(2 * x), "true", 255 * 2 * x)
print("u32 bound with u16 current:", 65535 * 510, (65535 * 510).bit_length(),
      65535 * 255, (65535 * 255).bit_length())
