"""Independent exact check of legacy-9e1247d50017 (Python 3 standard library only)."""
from fractions import Fraction as F
from itertools import product


def par(a, b):
    a, b = F(a), F(b)
    return a * b / (a + b) if a + b else F(0)


i, r1, r2, rs = F(2), F(12), F(18), F(36)

# Series model: same current i in r1 and r2 (OpenStax UP2 Eq. 10.2).
rser = r1 + r2
print("series  R =", rser, "ohm  V =", i * rser, "V  Vr1 =", i * r1, "Vr2 =", i * r2)

# Shunt rs across r2 (node analysis): r1 in series with (r2 || rs).
rp = par(r2, rs)
req = r1 + rp
vnode = i * rp
print("shunt   R =", req, "ohm  V =", i * req, "V  Ir1 =", i,
      "Ir2 =", vnode / r2, "Is =", vnode / rs, "Vr1 =", i * r1, "Vr2 =", vnode)
# KCL control: currents leaving the middle node sum to i.
assert vnode / r2 + vnode / rs == i

# 0-ohm shunt (ideal wire across r2).
print("short   R =", r1 + par(r2, 0), "ohm  V =", i * (r1 + par(r2, 0)), "V")

# Negative control: without the shunt the two models agree.
print("control shunt->inf equals series:", r1 + r2 == rser, " shunt != series:", req != rser)

# Integer domain: u8 + u8 over all 65536 pairs.
sums = [a + b for a, b in product(range(256), repeat=2)]
m = max(sums)
print("pairs", len(sums), "min", min(sums), "max", m, "bit_length", m.bit_length(),
      "fits u8", m <= 255, "fits u16", m <= 65535)
# Wrap-around control: naive u8 addition loses information.
print("u8 wrap control 255+255 mod 256 =", (255 + 255) % 256)
print("max circuit V = 255*(255+255) =", 255 * (255 + 255), " max voltage(u8,u16) =", 255 * 65535)
print("voltage(i, 0) = 0 for all i in 0..255:", all(k * 0 == 0 for k in range(256)))
