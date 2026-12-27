"""Independent recomputation of the toy layer arithmetic and geometric ratios
in deep-mantle-paper-table (parts A-E). Exact rationals; no inputs."""
from fractions import Fraction as F

u, b = F(-2, 10), F(6, 10)  # upper / bottom dlnrho in %
print("== toy weighted average  w*b + (1-w)*u ==")
for w in (F(1, 10), F(3, 4)):
    lay = w * b + (1 - w) * u
    ctl = w * u + (1 - w) * u
    print(f"w={w}: layered={lay} ({float(lay):+.4f}%), control={float(ctl):+.4f}%")
print(f"sign-change weight w* = {-u / (b - u)}")
for w in (F(0), F(1, 10), F(1, 5), F(1, 4), F(3, 10), F(1, 2), F(3, 4), F(1)):
    lay = w * b + (1 - w) * u
    print(f"  w={float(w):.2f}: layered={float(lay):+.4f}%")
for w in (F(1, 10), F(3, 4)):
    bz = -(1 - w) * u / w
    print(f"w={w}: bottom needed for zero mean = {bz} ({float(bz):+.4f}%)")

R = 3480  # PREM CMB radius, km


def shell(h1, h2):
    """Spherical shell volume between heights h1,h2 above CMB (4pi/3 dropped)."""
    return F(R + h2) ** 3 - F(R + h1) ** 3


print("== geometry: 100 km bottom layer share of a column ==")
for top in (391, 891):
    print(f"0-{top} km: thickness {100 / top:.4f}, shell volume {float(shell(0, 100) / shell(0, top)):.4f}")

print("== 0.5% over 0-667 km vs 1% over 0-350 km (volume x anomaly proxy) ==")
for top in (F(2000, 3), F(667)):
    p05, p1 = F(1, 200) * shell(0, top), F(1, 100) * shell(0, 350)
    print(f"top={float(top):.3f}: 0.5% x shell(0-top) = {float(p05):.4f} ({float(p05):.4e}); "
          f"1% x shell(0-350) = {float(p1):.4f} ({float(p1):.4e})  [fractional anomaly x km^3, 4pi/3 dropped]")
    r = shell(0, 350) / (F(1, 2) * shell(0, top))
    m1 = F(11, 10) * shell(0, 350)
    m05 = F(1, 2) * (F(11, 10) * shell(0, 350) + shell(350, top))
    print(f"top={float(top):.3f}: ratio={float(r):.4f}; with ref density 10% higher below 350 km: {float(m1 / m05):.4f}")
